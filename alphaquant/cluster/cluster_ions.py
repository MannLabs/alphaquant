"""Hierarchical proteoform clustering and differential-expression aggregation.

This module builds a hierarchical tree for each protein (fragments → peptides
→ modified peptides → unmodified peptides → protein) and performs two
*independent* statistical procedures at each level:

1. **Proteoform clustering** — pairwise double-differential tests assess
   whether sibling ions share the same fold change (null hypothesis: "ions
   have equal regulation"). The resulting similarity p-values are corrected
   with Benjamini-Yekutieli (appropriate for the intrinsic dependencies among
   pairwise comparisons) and then used for hierarchical clustering to separate
   proteoforms.

2. **Differential-expression aggregation** — the per-ion z-values from
   individual differential-expression tests (null hypothesis: "no change
   between conditions") are combined into parent-level z-values via Stouffer's
   method. This aggregation propagates evidence of regulation up the tree.

The two sets of p-values address fundamentally different questions and are
corrected separately. The Benjamini-Yekutieli correction in step 1 applies
*within* a single protein to the similarity matrix; the final protein-level
p-values produced by step 2 are later corrected across all proteins with
Benjamini-Hochberg (see ``diffquant_table.py``).
"""

import scipy.spatial.distance
import scipy.cluster.hierarchy
import alphaquant.cluster.cluster_utils as aqcluster_utils
import alphaquant.cluster.cluster_sorting as aq_cluster_sorting
import alphaquant.diffquant.diffutils as aqutils
import alphaquant.diffquant.diff_analysis as aq_diff_analysis
import alphaquant.diffquant.background_distributions as aq_diff_background
import statsmodels.stats.multitest as multitest
import numpy as np
import alphaquant.cluster.proteoform_statistics as aq_cluster_pfstats
import alphaquant.diffquant.doublediff_analysis as aq_diff_double
import numpy as np

import alphaquant.config.config as aqconfig
import logging
aqconfig.setup_logging()
LOGGER = logging.getLogger(__name__)


REGEX_FRGIONS_ISOTOPES = [[("(SEQ.*MOD.*CHARGE.*FRG)(ION.*)", "frgion"), ("(SEQ.*MOD.*CHARGE.*MS1)(ISO.*)", "ms1_isotopes"), ("(SEQ.*MOD.*CHARGE.*PREC)(URSOR.*)", "precursor")], [("(SEQ.*MOD.*CHARGE.*)(_FRG.*|_MS1.*|_PREC.*)", "mod_seq_charge")], [("(SEQ.*MOD.*)(CHARGE.*)", "mod_seq")], [("(SEQ.*)(MOD.*)", "seq")]]
LEVEL_NAMES = ['ion_type', 'mod_seq_charge', 'mod_seq', 'seq']
MAPPING_DICT = {'SEQ':'seq', 'MOD':'mod_seq', 'CHARGE':'mod_seq_charge', 'MS1ISOTOPES':'ms1_isotopes','FRGION':'frgion', 'PRECURSOR' : 'precursor'}
FCDIFF_CUTOFF_CLUSTERMERGE = 0

# Default clustering p-value thresholds below the gene level (the gene level uses run_pipeline's
# cluster_threshold_pval). Each threshold applies to the children of a node of that level: ion_type ->
# the ions of one type (e.g. the fragments of a precursor), mod_seq_charge -> the ion types (fragments,
# MS1, precursor) of a charged precursor, mod_seq -> the charge states of a modified peptide, seq -> the
# modification forms (e.g. unmodified vs. oxidised) of a peptide sequence. Children are split if their
# BY-corrected similarity p-value is below the threshold, so a lower threshold splits less.
# Override any subset per run via run_pipeline(cluster_thresholds_per_level=...).
# 'seq' was 1e-20 before commit ca28461 (2025-08-21).
LEVEL2PVALTHRESH = {'ion_type':0.01, 'mod_seq_charge':0.01, 'mod_seq':1e-20, 'seq':0.2}





def get_scored_clusterselected_ions(gene_name, diffions, normed_c1, normed_c2, ion2diffDist, p2z, deedpair2doublediffdist, pval_threshold_basis, fcfc_threshold, take_median_ion, fcdiff_cutoff_clustermerge, aggregation_mode="stouffer_decorrelation", level2pvalthresh=None):
    """Main entry point for hierarchical clustering and tree-based quantification of a protein.

    This function creates a hierarchical tree structure from fragment ions up to the protein level
    (fragments → peptides → modified peptides → unmodified peptides → protein), performs statistical
    clustering at each level to identify proteoforms, and computes aggregated statistics.

    Args:
        gene_name: Protein/gene identifier
        diffions: List of DifferentialIon objects for all ions belonging to this protein
        normed_c1: ConditionBackgrounds object for condition 1
        normed_c2: ConditionBackgrounds object for condition 2
        ion2diffDist: Dictionary mapping ion pairs to differential background distributions
        p2z: Cache dictionary for p-value to z-value conversions
        deedpair2doublediffdist: Cache for double-differential distributions used in clustering
        pval_threshold_basis: P-value threshold for determining if ions differ significantly
        fcfc_threshold: Fold-change difference threshold for clustering
        take_median_ion: If True, use median-centered ions for clustering
        fcdiff_cutoff_clustermerge: Fold-change threshold for merging similar clusters
        aggregation_mode: Strategy for combining child z-values (see cluster_utils.AGGREGATION_MODES)
        level2pvalthresh: {level: p-value threshold} for the levels below the gene level, as returned by
            ``resolve_level2pvalthresh``; None means ``LEVEL2PVALTHRESH``

    Returns:
        anytree.Node: Root node of the hierarchical tree containing all statistics and clustering results
    """
    #typefilter = TypeFilter('successive')

    global FCDIFF_CUTOFF_CLUSTERMERGE
    FCDIFF_CUTOFF_CLUSTERMERGE = fcdiff_cutoff_clustermerge


    diffions = sorted(diffions, key = lambda x : x.name)
    name2diffion = {x.name : x for x in diffions}
    root_node = create_hierarchical_ion_grouping(gene_name, diffions)
    add_reduced_names_to_root(root_node)
    #LOGGER.info(anytree.RenderTree(root_node))
    root_node_clust = cluster_along_specified_levels(root_node, name2diffion, normed_c1, normed_c2, ion2diffDist, p2z, deedpair2doublediffdist, pval_threshold_basis, fcfc_threshold, take_median_ion, aggregation_mode=aggregation_mode, level2pvalthresh=level2pvalthresh)

    level_sorted_nodes = [[node for node in children] for children in anytree.ZigZagGroupIter(root_node_clust)]
    level_sorted_nodes.reverse() #the base nodes are first

    root_node_lvl = level_sorted_nodes[-1]
    if len(root_node_lvl)!=1:
        Exception("there should be only one root node!")

    root_node_annot =root_node_lvl[0]
    return root_node_annot


import anytree
import re
def create_hierarchical_ion_grouping(gene_name, diffions):
    #regex patterns sorted from bottom to top in the following way list(list(tuple(pattern, name))): first instance of list represents the level of the tree, second instance represents the different nodes available on this level (for example FRgIon, MS1 are on the same level)

    nodes = [anytree.Node(x.name, type = "base", level = "base",cluster = -1, is_included = True) for x in diffions] #construct the base nodes

    for level_idx, level in enumerate(REGEX_FRGIONS_ISOTOPES):
        name2node = {}
        for pattern2name in level:
            for node in nodes:
                if (re.match(pattern2name[0], node.name)):
                    level_name = LEVEL_NAMES[level_idx]
                    m = re.match(pattern2name[0], node.name)
                    matching_name = m.group(1)
                    name2node[matching_name] = name2node.get(matching_name, anytree.Node(matching_name,  type = pattern2name[1], level = level_name,cluster = -1, is_included = True))
                    node.parent = name2node.get(matching_name)

        if len(name2node.keys())>0:
            nodes = list(name2node.values())

    root_node = anytree.Node(gene_name, type = "gene", level = "gene",cluster = 0, is_included = True)

    for node in nodes:
        node.parent = root_node

    return root_node

def add_reduced_names_to_root(node):
    for child in node.children:
        add_reduced_names_to_root(child)
    if node.parent:
        node.name_reduced = node.name.replace(node.parent.name, "")
    else:
        node.name_reduced = node.name


import pandas as pd
def cluster_along_specified_levels(root_node, ionname2diffion, normed_c1, normed_c2, ion2diffDist, p2z, deedpair2doublediffdist, pval_threshold_basis, fcfc_threshold, take_median_ion, aggregation_mode="stouffer_decorrelation", level2pvalthresh=None):#~60% of overall runtime
    """Performs hierarchical clustering at each level of the tree from bottom to top.

    Starting from base ions (fragments/MS1), this function iterates through each level
    of the tree hierarchy and performs statistical clustering to identify groups of ions
    with similar quantitative behavior (proteoforms). At each level, ions are tested
    pairwise for consistent fold-change differences, clustered hierarchically, and
    statistics are aggregated to parent nodes.

    Important: this function interleaves two *independent* statistical procedures
    that address different questions:

    1. **Proteoform clustering** (``find_fold_change_clusters``): tests whether
       pairs of sibling ions (e.g. two peptides of the same protein) have
       *different* fold changes, i.e. whether they belong to different
       proteoforms. The resulting pairwise p-values form a dependent similarity
       matrix that is corrected for multiple testing with Benjamini-Yekutieli
       (appropriate for dependent tests) *before* hierarchical clustering.

    2. **Differential-expression aggregation** (``aggregate_node_properties``):
       combines the per-ion z-values (derived from individual differential
       expression tests) into a single parent-level z-value via Stouffer's
       method. These z-values quantify *how much* each ion changes between
       conditions and are unrelated to the proteoform-similarity p-values
       from step 1.

    The Benjamini-Yekutieli correction in step 1 therefore precedes the
    Stouffer aggregation in step 2 by design, because they operate on
    different null hypotheses: step 1 asks "do these two peptides differ
    from each other?" while step 2 asks "does this protein change between
    conditions?". The final protein-level p-values produced in step 2
    are later corrected with Benjamini-Hochberg across all proteins (see
    ``diffquant_table.py``).

    Args:
        root_node: Root of the hierarchical tree (protein level)
        ionname2diffion: Dictionary mapping ion names to DifferentialIon objects
        normed_c1: ConditionBackgrounds for condition 1
        normed_c2: ConditionBackgrounds for condition 2
        ion2diffDist: Dictionary of differential background distributions
        p2z: Cache for p-value to z-value conversions
        deedpair2doublediffdist: Cache for double-differential distributions
        pval_threshold_basis: P-value threshold for clustering decisions
        fcfc_threshold: Fold-change threshold for clustering
        take_median_ion: Whether to use median-centered ions
        aggregation_mode: Strategy for combining child z-values (see cluster_utils.AGGREGATION_MODES)

    Returns:
        anytree.Node: The root node with all clustering annotations and aggregated statistics
    """
    #typefilter object specifies filtering and clustering of the nodes
    aqcluster_utils.assign_properties_to_base_ions(root_node, ionname2diffion, normed_c1, normed_c2)

    for level_nodes in  aqcluster_utils.iterate_through_tree_levels_bottom_to_top(root_node):
        nodetypes_at_level = list(set([node.type for node in level_nodes]))
        if nodetypes_at_level == ["base"]:
            continue
        for node_type in nodetypes_at_level:
            type_nodes = [x for x in level_nodes if x.type == node_type] #this gets e.g. all the precursors
            if len(type_nodes)==0:
                continue
            for type_node in type_nodes: #this goes through each precursor individually and clusters the children
                child_nodes = type_node.children
                grouped_mainclust_leafs = aqcluster_utils.get_grouped_mainclust_leafs(child_nodes) #leafs are excluded if they are not in the main cluster

                if len(grouped_mainclust_leafs)==0: #this means the leafs were previously excluded
                    exclude_node(type_node)
                    continue

                if len(grouped_mainclust_leafs)==1:
                    childnode2clust = get_childnode2clust_for_single_ion(type_node)
                else:
                    if take_median_ion:
                        grouped_mainclust_leafs = aqcluster_utils.select_median_fc_leafs(grouped_mainclust_leafs)
                    diffions = aqcluster_utils.map_grouped_leafs_to_diffions(grouped_mainclust_leafs, ionname2diffion) #the diffions are the ions that are actually compared
                    childnode2clust = find_fold_change_clusters(type_node, diffions, normed_c1, normed_c2, ion2diffDist, p2z, deedpair2doublediffdist, pval_threshold_basis, fcfc_threshold, level2pvalthresh=level2pvalthresh) #the clustering is performed on the child nodes
                    childnode2clust = merge_similar_clusters_if_applicable(childnode2clust, type_node, fcdiff_cutoff_clustermerge = FCDIFF_CUTOFF_CLUSTERMERGE)
                    childnode2clust = aq_cluster_sorting.decide_cluster_order(childnode2clust)

                aq_cluster_pfstats.add_proteoform_statistics_to_nodes(childnode2clust, take_median_ion, normed_c1, normed_c2, ion2diffDist, p2z, deedpair2doublediffdist)
                aqcluster_utils.assign_clusterstats_to_type_node(type_node, childnode2clust)
                aqcluster_utils.annotate_mainclust_leaves(childnode2clust)
                aqcluster_utils.assign_cluster_number(type_node, childnode2clust)
                aqcluster_utils.aggregate_node_properties(type_node,only_use_mainclust=True, peptide_outlier_filtering=False, aggregation_mode=aggregation_mode)

    return root_node

def get_childnode2clust_for_single_ion(type_node):
    type_node.num_clusters = 1
    type_node.num_mainclusts = 1
    type_node.frac_mainclust = 1
    return {type_node.children[0]: 0}


def find_fold_change_clusters(type_node, diffions, normed_c1, normed_c2, ion2diffDist, p2z, deedpair2doublediffdist, pval_threshold_basis, fcfc_threshold, level2pvalthresh=None):
    """Cluster sibling ions by the similarity of their fold changes (proteoform inference).

    For each pair of sibling ion groups, a *double-differential* test
    (``evaluate_similarity``) computes a p-value for the null hypothesis that
    their fold changes are equal (i.e. they belong to the same proteoform).
    These pairwise p-values form a condensed similarity matrix that is
    corrected for multiple testing with the Benjamini-Yekutieli procedure
    (``get_multiple_testing_corrected_condensed_similarity_matrix``), which is
    appropriate here because the pairwise comparisons are intrinsically
    dependent. The corrected matrix is then converted to a distance matrix and
    subjected to Ward hierarchical clustering.

    Note: the p-values computed and corrected here test *inter-ion similarity*
    for proteoform grouping. They are entirely separate from the per-ion
    differential-expression p-values that are later aggregated via Stouffer's
    method in ``aggregate_node_properties``.

    Args:
        type_node: Parent node whose children are being clustered
        diffions: List of lists of DifferentialIon objects, one sublist per
            child node, e.g. ``[[fragion1_prec1, fragion2_prec1], [fragion1_prec2]]``
        normed_c1: ConditionBackgrounds for condition 1
        normed_c2: ConditionBackgrounds for condition 2
        ion2diffDist: Mapping of ion pairs to differential background distributions
        p2z: Cache for p-value to z-value conversions
        deedpair2doublediffdist: Cache for double-differential distributions
        pval_threshold_basis: P-value threshold at the gene level for cutting the
            clustering dendrogram; thresholds for lower levels are looked up in
            ``LEVEL2PVALTHRESH``
        fcfc_threshold: Minimum fold-change difference below which two ion groups
            are assumed similar without a formal test
        level2pvalthresh: {level: p-value threshold} for the levels below the gene level; None means
            ``LEVEL2PVALTHRESH``

    Returns:
        list[tuple[Node, int]]: Pairs of (child node, cluster index) sorted by
            node name for reproducibility
    """

    pval_threshold_basis = get_pval_threshold_basis(type_node, pval_threshold_basis, level2pvalthresh=level2pvalthresh)
    diffions_idxs = [[x] for x in range(len(diffions))]
    diffions_fcs = aqcluster_utils.get_fcs_ions(diffions)
    #mt_corrected_pval_thresh = pval_threshold_basis/len(diffions)
    condensed_similarity_matrix = scipy.spatial.distance.pdist(diffions_idxs, lambda idx1, idx2: evaluate_similarity(idx1[0], idx2[0], diffions, diffions_fcs, normed_c1, normed_c2, ion2diffDist,p2z,
                                                                                                   deedpair2doublediffdist, fcfc_threshold)) #gives p-values of the pairwise comparisons of the ions
    condensed_similarity_matrix_mt_corrected = get_multiple_testing_corrected_condensed_similarity_matrix(condensed_similarity_matrix)
    condensed_distance_matrix_mt_corrected = 1/condensed_similarity_matrix_mt_corrected

    after_clust = scipy.cluster.hierarchy.ward(condensed_distance_matrix_mt_corrected)
    if not scipy.cluster.hierarchy.is_valid_linkage(after_clust):
        # With many exactly identical distances (e.g. most corrected similarity p-values = 1), scipy's Ward
        # (nearest-neighbour chain) can return an invalid linkage that merges a cluster with itself, and
        # fcluster raises "Linkage 'Z' uses the same cluster more than once" (seen for Dync1h1, 154 peptides).
        # Break the exact ties deterministically (relative change <= len * 1e-12) and recompute.
        LOGGER.warning(f"invalid Ward linkage for {type_node.level} {type_node.name} ({len(diffions)} children, tied distances); recomputing with deterministic tie-break")
        tiebroken = condensed_distance_matrix_mt_corrected * (1 + np.arange(len(condensed_distance_matrix_mt_corrected)) * 1e-12)
        after_clust = scipy.cluster.hierarchy.ward(tiebroken)
    clustered = scipy.cluster.hierarchy.fcluster(after_clust, 1/(pval_threshold_basis), criterion='distance')
    clustered = aqcluster_utils.exchange_cluster_idxs(clustered)

    childnode2clust = [(type_node.children[ion_idx],clust_idx) for ion_idx, clust_idx in zip(list(range(len(clustered))),clustered)]
    childnode2clust = sorted(childnode2clust, key = lambda x : x[0].name) #sort list for reproducibility


    return childnode2clust

def get_pval_threshold_basis(type_node, pval_threshold_basis, level2pvalthresh=None):
    """P-value threshold for clustering the children of ``type_node``: ``pval_threshold_basis``
    (run_pipeline ``cluster_threshold_pval``) at the gene level, otherwise the level's entry in
    ``level2pvalthresh`` (run_pipeline ``cluster_thresholds_per_level``, resolved), or in ``LEVEL2PVALTHRESH``
    if None."""
    if type_node.level == "gene":
        return pval_threshold_basis
    thresholds = LEVEL2PVALTHRESH if level2pvalthresh is None else level2pvalthresh
    return thresholds.get(type_node.level, 0.2)


def resolve_level2pvalthresh(overrides=None):
    """Clustering p-value thresholds for all levels below the gene level: the defaults in
    ``LEVEL2PVALTHRESH`` with ``overrides`` (a dict with any subset of the levels) applied.

    Raises ValueError for unknown levels or thresholds outside (0, 1].
    """
    overrides = dict(overrides or {})
    unknown = sorted(set(overrides) - set(LEVEL2PVALTHRESH))
    if unknown:
        raise ValueError(f"unknown clustering level(s) {unknown}; valid levels: {list(LEVEL2PVALTHRESH)}")
    for level, threshold in overrides.items():
        if not 0 < float(threshold) <= 1:
            raise ValueError(f"clustering threshold for level '{level}' must be in (0, 1], got {threshold}")
    return {**LEVEL2PVALTHRESH, **{level: float(threshold) for level, threshold in overrides.items()}}

def get_multiple_testing_corrected_condensed_similarity_matrix(condensed_distance_matrix: np.array):
    """Apply Benjamini-Yekutieli FDR correction to pairwise ion-similarity p-values.

    The condensed matrix contains p-values from *double-differential* tests
    between all pairs of sibling ions (see ``evaluate_similarity``). Each
    p-value tests the null hypothesis that two ions share the same fold
    change. Because every ion appears in multiple pairwise comparisons, the
    tests are intrinsically dependent, which is why the Benjamini-Yekutieli
    (``fdr_by``) procedure is used instead of Benjamini-Hochberg.

    These corrected p-values are used exclusively for proteoform clustering
    (deciding which ions belong together) and are unrelated to the per-ion
    differential-expression p-values that are later aggregated via Stouffer's
    method.

    Args:
        condensed_distance_matrix: 1-D array of pairwise similarity p-values
            in scipy condensed-matrix format.

    Returns:
        np.array: Corrected p-values in the same condensed-matrix layout.
    """
    _, corrected_pvalues, _, _ = multitest.multipletests(condensed_distance_matrix, method='fdr_by')
    return corrected_pvalues


def merge_similar_clusters_if_applicable(childnode2clust, type_node, fcdiff_cutoff_clustermerge = 0.5):
    if type_node.level == "gene":
        return merge_similar_clusters(childnode2clust, fcdiff_cutoff_clustermerge)
    else:
        return childnode2clust


def merge_similar_clusters(childnode2clust, fcdiff_cutoff_clustermerge = 0.5):
    clust2childnodes = aqutils.invert_tuple_list_w_nonunique_values(childnode2clust)

    if len(clust2childnodes.keys())==1:
        return childnode2clust

    clust2fc = {}
    for clust, childnodes in clust2childnodes.items():
        clust2fc[clust] = np.median([x.fc for x in childnodes])

    clusters = list(clust2fc.keys())
    clust_idxs = [[x] for x in range(len(clusters))]

    condensed_distance_matrix = scipy.spatial.distance.pdist(clust_idxs, lambda idx1, idx2: compare_fcdistance(clusters, idx1, idx2, clust2fc))
    after_clust = scipy.cluster.hierarchy.complete(condensed_distance_matrix)
    clustered = scipy.cluster.hierarchy.fcluster(after_clust, fcdiff_cutoff_clustermerge, criterion='distance')

    childnode2clust = update_childnode2clust(childnode2clust, clusters, clustered)

    return childnode2clust


def compare_fcdistance(clusters, idx1, idx2, clust2fc):
    clust1 = clusters[idx1[0]]
    clust2 = clusters[idx2[0]]

    fc1 = clust2fc.get(clust1)
    fc2 = clust2fc.get(clust2)

    return abs(fc1-fc2)



def update_childnode2clust(childnode2clust, old_clusters, new_clusters):
    old2new = dict(zip(old_clusters, new_clusters))
    childnode2clust_new = []
    for childnode, old_clust in childnode2clust:
        new_clust = old2new[old_clust]
        childnode2clust_new.append((childnode, new_clust))
    return childnode2clust_new




def evaluate_similarity(idx1: int, idx2: int,
                        diffions: list[aq_diff_analysis.DifferentialIon],
                        fcs: list[list[int]],
                        normed_c1: aq_diff_background.BackGroundDistribution,
                        normed_c2: aq_diff_background.BackGroundDistribution,
                        ion2diffDist: dict[str, aq_diff_background.SubtractedBackgrounds],
                        p2z: dict[str, str],
                        deedpair2doublediffdist: dict[tuple[aq_diff_background.SubtractedBackgrounds, aq_diff_background.SubtractedBackgrounds],aq_diff_background.SubtractedBackgrounds],
                        fcfc_threshold: float) -> float:
    """
    Evaluate the statistical similarity between two sets of ions based on their properties and fold changes.

    This function calculates a p-value representing the statistical similarity between two sets of ions,
    testing the null hypothesis that the two sets are not significantly different.

    Args:
        idx1 (int): Index of the first set of ions in the diffions list.
        idx2 (int): Index of the second set of ions in the diffions list.
        diffions (list[aq_diff_analysis.DifferentialIon]): List of ion objects, each containing a 'name' attribute.
        fcs (list[list]): List of fold change values corresponding to each set of ions.
        normed_c1 (aq_diff_background.BackGroundDistribution): Background distributions for condition 1.
        normed_c2 (aq_diff_background.BackGroundDistribution): Background distributions for condition 2.
        ion2diffDist (dict[str, aq_diff_background.SubtractedBackgrounds]): Mapping of ion pairs to their difference distributions.
        p2z (dict[str, str]): Dictionary for converting p-values to z-scores.
        deedpair2doublediffdist (dict[tuple[aq_diff_background.SubtractedBackgrounds, aq_diff_background.SubtractedBackgrounds], aq_diff_background.SubtractedBackgrounds]): Mapping of ion pairs to their double difference distributions.
        fcfc_threshold (float): Threshold for considering fold changes as similar.

    Returns:
        float: A p-value where higher values suggest greater similarity between ion sets.
               Returns 0.99 for fold changes below fcfc_threshold.
    """

    ions1 = [x.name for x in diffions[idx1]]
    ions2 = [x.name for x in diffions[idx2]]
    fc1 = fcs[idx1]
    fc2 = fcs[idx2]

    if abs((fc1-fc2)) < fcfc_threshold:
        return 0.99 #

    fcfc, pval = aq_diff_double.calc_doublediff_score(ions1, ions2, normed_c1, normed_c2,ion2diffDist,p2z, deedpair2doublediffdist)
    return (pval + 1e-17)



# Cell
import anytree
def exclude_node(node):
    node.is_included = False
    for descendant in node.descendants:
        descendant.is_included = False
