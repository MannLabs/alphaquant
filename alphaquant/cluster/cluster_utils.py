# Cell
import anytree
from statistics import NormalDist
import numpy as np
import collections
import alphaquant.config.variables as aqvariables
from anytree import Node, LevelOrderGroupIter
import re

import alphaquant.config.config as aqconfig
import logging
aqconfig.setup_logging()
LOGGER = logging.getLogger(__name__)

TYPES = ["base","frgion", "ms1_isotopes", "mod_seq_charge", "mod_seq", "seq", "gene"]
LEVELS = ["base","ion_type", "ion_type", "mod_seq_charge", "mod_seq", "seq", "gene"]
LEVELS_UNIQUE = ["base","ion_type", "mod_seq_charge", "mod_seq", "seq", "gene"]
TYPE2LEVEL = dict(zip(TYPES, LEVELS))

DEFAULT_AGGREGATION_MODE = "stouffer_decorrelation"
AGGREGATION_MODES = (
    "stouffer_decorrelation",
    "mean_z",
    "median_z",
    "min_median_max_z",
    "min_max_z",
    "summed_z",
)
_LEGACY_AGGREGATION_MODES = ("stouffer_icc",)

# Node types where alternative aggregation modes (mean_z, median_z, …) may
# be selected via the aggregation_mode parameter.  For all other node types,
# Stouffer is always used.
_DEPENDENT_NODE_TYPES = {"frgion", "ms1_isotopes"}

def node_is_excluded_from_aggregation(node):
    """Return True for children removed by post-clustering correction steps."""
    return (
        getattr(node, "exclude_residual_decorrelation", False)
        or getattr(node, "exclude_ptm_fragment_selection", False)
    )


def apply_protein_adjustments(protnode, z_normed):
    """Apply the protein-level variance factor and t reference to a z-value."""
    vif = getattr(protnode, "protein_vif", 1.0)
    if vif > 1.0:
        z_normed = z_normed / np.sqrt(vif)
    tail = getattr(protnode, "protein_tail", None)
    if tail is not None:
        import scipy.stats
        df = max(tail[1], 2.5)
        p_t = 2.0 * scipy.stats.t.sf(abs(z_normed) * np.sqrt(df / (df - 2.0)), df)
        p_t = max(p_t, 2.0 * scipy.stats.norm.sf(abs(z_normed)))
        if p_t > 0:
            z_normed = float(np.sign(z_normed) * scipy.stats.norm.isf(p_t / 2.0))
    return z_normed


def aggregate_node_properties(node, only_use_mainclust, peptide_outlier_filtering=False, aggregation_mode=DEFAULT_AGGREGATION_MODE):
    """Aggregates differential-expression statistics from child nodes to a parent node.

    This is the core function for propagating statistics up the hierarchical tree
    structure. It combines z-values, fold changes, and quality metrics from child
    nodes (e.g. peptides) into parent node (e.g. protein) statistics using
    Stouffer's Z-score method (``sum_and_re_scale_zvalues``). The aggregation can
    optionally exclude proteoform variants (non-main clusters) and filter outlier
    children.

    The z-values aggregated here originate from *per-ion differential-expression*
    tests (null hypothesis: "no change between conditions for this ion"). They
    are *not* the proteoform-similarity p-values computed in
    ``find_fold_change_clusters``, which test a different null hypothesis
    ("do two ions share the same fold change?") and are corrected separately
    with Benjamini-Yekutieli *before* this function is called. In other words,
    the Benjamini-Yekutieli correction applied during proteoform clustering and
    the Stouffer aggregation performed here address independent statistical
    questions and operate on different sets of p-values.

    Args:
        node: The parent node whose properties will be computed from its children
        only_use_mainclust: If True, only use children in the main cluster (cluster==0),
                          excluding proteoform variants
        peptide_outlier_filtering: If True and node is a protein, exclude peptides
                                  identified as statistical outliers (default: False)
        aggregation_mode: Strategy for combining child z-values at dependent levels
            (frgion, ms1_isotopes). Higher levels always use Stouffer.
            Can be a single string applied to all dependent levels, or a dict
            mapping node types to modes (e.g. ``{"frgion": "stouffer_decorrelation",
            "ms1_isotopes": "median_z"}``).  Allowed mode strings:
            "stouffer_decorrelation" - Stouffer's method used after residual decorrelation (default)
            "mean_z"       - arithmetic mean of z-values
            "median_z"     - median z-value
            "min_median_max_z" - combine min, median, max z-values assuming independence
            "min_max_z"    - combine min, max z-values assuming independence (2-point summary)
            "summed_z"     - classic Stouffer assuming independence (rho=0, ignores ICC)

    Side effects:
        Sets node.z_val, node.p_val, node.fc, node.cv, node.min_intensity,
        node.min_reps, node.fraction_consistent, and optionally node.ml_score
        based on aggregated child values. node.total_intensity is not touched here:
        it is the sum over all ions, set once by assign_total_intensity_from_all_ions.
    """
    if only_use_mainclust:
        childs = [
            x for x in node.children
            if x.is_included & (x.cluster == 0) and not node_is_excluded_from_aggregation(x)
        ]
    else:
        childs = [
            x for x in node.children
            if x.is_included and not node_is_excluded_from_aggregation(x)
        ]

    if len(childs) == 0:
        if any(node_is_excluded_from_aggregation(x) for x in node.children):
            # Residual decorrelation and PTM fragment selection together exhausted
            # all eligible children. Keep the existing z-value so this node still
            # contributes to higher levels — cascading the exclusion upward would
            # double-penalise PTM data where both filters operate independently.
            return
        raise ValueError(f"Node {node.name!r} ({node.type}) has no eligible children to aggregate.")

    childs_zfiltered = get_selected_nodes_for_zvalcalc(childs, peptide_outlier_filtering, node)

    if len(childs_zfiltered) == 0:
        if any(node_is_excluded_from_aggregation(x) for x in node.children):
            return
        raise ValueError(f"Node {node.name!r} ({node.type}) has no eligible children after filtering.")


    zvals = get_feature_numpy_array_from_nodes(nodes=childs_zfiltered, feature_name="z_val")
    fcs =  get_feature_numpy_array_from_nodes(nodes=childs_zfiltered, feature_name="fc")
    cvs = get_feature_numpy_array_from_nodes(nodes=childs, feature_name="cv")
    min_intensities = get_feature_numpy_array_from_nodes(nodes = childs, feature_name = "min_intensity")

    min_intensity = np.median(min_intensities)
    min_reps_childs = get_feature_numpy_array_from_nodes(nodes = childs, feature_name = "min_reps")
    min_reps = np.median(min_reps_childs)
    if np.isnan(min_intensity) or np.isnan(min_reps):
        Exception("values could not be determined!")

    fraction_consistent = sum([x.fraction_consistent/len(node.children) for x in childs if x.cluster ==0])

    rho = effective_icc(node, childs_zfiltered)
    if node.type not in _DEPENDENT_NODE_TYPES:
        effective_mode = DEFAULT_AGGREGATION_MODE
    elif isinstance(aggregation_mode, dict):
        effective_mode = aggregation_mode.get(node.type, DEFAULT_AGGREGATION_MODE)
    else:
        effective_mode = aggregation_mode

    # median-on-collapse: pruning left one survivor where the parent had several, so the
    # children were near-duplicates. Take the median of all eligible children's z instead of
    # the survivor's, recovering within-group evidence without over-counting correlation.
    if getattr(aqvariables, "MEDIAN_ON_COLLAPSE", False) and len(childs_zfiltered) == 1:
        all_eligible = [
            x for x in node.children
            if x.is_included and (not only_use_mainclust or x.cluster == 0)
        ]
        if len(all_eligible) > 1:
            all_z = get_feature_numpy_array_from_nodes(nodes=all_eligible, feature_name="z_val")
            all_z = all_z[np.isfinite(all_z)]
            if len(all_z) > 1:
                zvals = all_z
                effective_mode = "median_z"

    z_normed = combine_zvalues(zvals, rho=rho, mode=effective_mode)

    if node.type == "gene":
        z_normed = apply_protein_adjustments(node, z_normed)

    p_val = transform_znormed_to_pval(z_normed)
    p_val = set_bounds_for_p_if_too_extreme(p_val)

    node.z_val = z_normed
    node.p_val = p_val


    node.fc = np.median(fcs)
    node.fraction_consistent = fraction_consistent
    node.cv = min(cvs)
    node.min_intensity = min_intensity
    node.min_reps = min_reps
    node.missingval = False

    if hasattr(node.children[0], 'ml_score'):
        ml_scores = get_feature_numpy_array_from_nodes(nodes = childs, feature_name = "ml_score")
        node.ml_score = sum_ml_scores(ml_scores)


def get_feature_numpy_array_from_nodes(nodes, feature_name ,dtype = 'float'):
    generator = (x.__dict__.get(feature_name) for x in nodes)
    return np.fromiter(generator, dtype=dtype)

def _select_peptides_around_median_z(peptide_nodes, max_peptides=31):
    """
    Selects peptides closest to the median z-value.

    When a protein has more than max_peptides peptides, this function selects
    the max_peptides peptides that have z-values closest to the median z-value.
    This helps to avoid biasing the protein-level statistics with extreme peptides.

    Args:
        peptide_nodes: List of peptide nodes with z_val attributes
        max_peptides: Maximum number of peptides to keep (default: 31)

    Returns:
        List of peptide nodes closest to median z-value (up to max_peptides)
    """
    if len(peptide_nodes) <= max_peptides:
        return peptide_nodes

    # Get z-values and calculate median
    z_values = [node.z_val for node in peptide_nodes]
    median_z = np.median(z_values)

    # Calculate distance from median for each peptide
    peptide_distances = [(node, abs(node.z_val - median_z)) for node in peptide_nodes]

    # Sort by distance from median (closest first)
    peptide_distances.sort(key=lambda x: x[1])

    # Select the max_peptides closest to median
    selected_peptides = [node for node, _ in peptide_distances[:max_peptides]]

    return selected_peptides

def get_selected_nodes_for_zvalcalc(childs, peptide_outlier_filtering, node):
    if peptide_outlier_filtering and node.type == "gene":
        filtered_childs = [x for x in childs if not x.is_outlier_peptide]
        # Additional restriction: cap the number of peptides (closest to median z-value).
        # Cap is configurable via MAX_PEPTIDES_PER_PROTEIN (disabled by default); None disables it.
        cap = aqvariables.MAX_PEPTIDES_PER_PROTEIN
        if cap is not None and len(filtered_childs) > cap:
            filtered_childs = _select_peptides_around_median_z(filtered_childs, max_peptides=cap)
        return filtered_childs

    if node.type == "frgion":
        filtered = childs
        if aqvariables.ION_OUTLIER_MAD_THRESHOLD is not None:
            filtered = _filter_ions_by_mad(filtered, aqvariables.ION_OUTLIER_MAD_THRESHOLD)
        if aqvariables.MAX_N_FRAGMENTS is not None and len(filtered) > aqvariables.MAX_N_FRAGMENTS:
            filtered = _select_peptides_around_median_z(filtered, max_peptides=aqvariables.MAX_N_FRAGMENTS)
        if aqvariables.CLASSIC_FRAGMENT_OUTLIER_FILTERING:
            filtered = remove_outlier_fragion_childs(filtered)
        return filtered

    return childs

def _filter_ions_by_mad(nodes, threshold):
    """Remove ion nodes whose z-value is a MAD-outlier among siblings.

    Requires at least 4 nodes to attempt filtering, and always retains
    at least 2 nodes (the two closest to the median).

    Args:
        nodes: List of child nodes with z_val attributes.
        threshold: Number of scaled-MAD units beyond which a node is
            considered an outlier (e.g. 3.0).

    Returns:
        Filtered list of nodes with outliers removed.
    """
    if len(nodes) < 4:
        return nodes

    z_vals = np.array([n.z_val for n in nodes])
    median_z = float(np.median(z_vals))

    robust_std = _robust_std_estimate(z_vals, median_z)
    if robust_std == 0:
        return nodes

    cutoff = threshold * robust_std
    kept = [n for n in nodes if abs(n.z_val - median_z) <= cutoff]

    if len(kept) < 2:
        kept = sorted(nodes, key=lambda n: abs(n.z_val - median_z))[:2]

    return kept

def _robust_std_estimate(values, median):
    """Estimate std via scaled MAD, falling back to IQR if MAD is zero."""
    MAD_SCALE = 1.4826  # makes MAD consistent with std for normal data
    IQR_SCALE = 1.349   # makes IQR consistent with std for normal data

    mad = float(np.median(np.abs(values - median)))
    if mad > 0:
        return MAD_SCALE * mad

    q75, q25 = np.percentile(values, [75, 25])
    iqr = float(q75 - q25)
    if iqr > 0:
        return iqr / IQR_SCALE

    return 0.0

import math

def remove_outlier_fragion_childs(childs):
    """Filters extreme fragment ions before aggregating to peptide level.

    When a peptide has many fragment ions, this function selects a subset to avoid
    bias from extreme outliers. For >4 fragments, it keeps the 4 most central fragments
    (ranked by z-value). For ≤4 fragments, all are retained.

    This function also sets the is_outlier_fragment attribute on all child nodes to
    mark which fragments are excluded from aggregation (similar to is_outlier_peptide
    for peptides).

    Args:
        childs: List of fragment ion nodes (children of a peptide node)

    Returns:
        list: Filtered subset of fragment ion nodes to use for aggregation
    """
    zvals = get_feature_numpy_array_from_nodes(nodes=childs, feature_name="z_val")
    if len(zvals) > 4:
        sorted_idxs_zvals = np.argsort(zvals)
        median_idx = math.floor(len(zvals)/2)
        idx_start = median_idx - 2
        idx_end = median_idx + 2
        idxs_to_use = sorted_idxs_zvals[idx_start:idx_end]
    else:
        # When there are 4 or fewer children, use all of them
        idxs_to_use = list(range(len(childs)))

    # Mark which fragments are outliers (excluded from aggregation)
    idxs_to_use_set = set(idxs_to_use)
    for i, child in enumerate(childs):
        child.is_outlier_fragment = i not in idxs_to_use_set

    return [childs[idx] for idx in idxs_to_use]


def apply_ptm_fragment_selection(protnodes, max_keep=8):
    """Apply PTM low-|Z| fragment filtering after residual decorrelation.

    For every ``frgion`` parent, currently eligible base-ion children are sorted
    by ``abs(z_val)``.  The least extreme children through the median rank are
    retained, capped by ``max_keep``.  The default ``max_keep=8`` matches the
    legacy PTM fragment-selection rule in ``remove_outlier_fragion_childs``.

    Returns:
        tuple[int, int]: ``(children_dropped, parents_touched)``.
    """
    try:
        max_keep = int(max_keep)
    except (TypeError, ValueError):
        max_keep = 8
    max_keep = max(1, max_keep)

    n_dropped = 0
    n_touched = 0
    for protnode in protnodes:
        for parent in anytree.PreOrderIter(protnode):
            if getattr(parent, "type", None) != "frgion":
                continue
            eligible = [
                child for child in parent.children
                if child.is_included and not node_is_excluded_from_aggregation(child)
            ]
            n_live = len(eligible)
            if n_live <= 1:
                continue

            keep_n = min((n_live // 2) + 1, max_keep, n_live)
            if keep_n >= n_live:
                continue

            zvals = get_feature_numpy_array_from_nodes(
                nodes=eligible, feature_name="z_val")
            order = np.argsort(np.abs(zvals))
            kept = {eligible[idx] for idx in order[:keep_n]}
            dropped_here = 0
            for child in eligible:
                keep = child in kept
                child.exclude_ptm_fragment_selection = not keep
                if not keep:
                    child.is_outlier_fragment = True
                    dropped_here += 1
                elif not getattr(child, "is_outlier_fragment", False):
                    child.is_outlier_fragment = False
            if dropped_here:
                n_dropped += dropped_here
                n_touched += 1

    return n_dropped, n_touched


def combine_zvalues(zvals, rho=0.0, mode=DEFAULT_AGGREGATION_MODE):
    """Dispatch function that selects the z-value combination strategy.

    Args:
        zvals: Array or list of z-values to combine
        rho: Correlation design-effect parameter for Stouffer aggregation.
        mode: One of AGGREGATION_MODES

    Returns:
        float: Combined z-value on a standard normal scale
    """
    if mode not in AGGREGATION_MODES and mode not in _LEGACY_AGGREGATION_MODES:
        raise ValueError(f"Unknown aggregation mode: {mode!r}. Choose from {AGGREGATION_MODES}")

    if len(zvals) == 1:
        return zvals[0]

    if mode in ("stouffer_decorrelation", "stouffer_icc"):
        return sum_and_re_scale_zvalues(zvals, rho=rho)
    elif mode == "mean_z":
        return _combine_mean_z(zvals)
    elif mode == "median_z":
        return _combine_median_z(zvals)
    elif mode == "min_median_max_z":
        return _combine_min_median_max_z(zvals)
    elif mode == "min_max_z":
        return _combine_min_max_z(zvals)
    elif mode == "summed_z":
        return _combine_summed_z(zvals)


def _combine_mean_z(zvals):
    """Arithmetic mean of z-values — treats children as a single effective measurement."""
    return float(np.mean(zvals))


def _combine_median_z(zvals):
    """Median z-value — robust to outlier children."""
    return float(np.median(zvals))


def _combine_min_median_max_z(zvals):
    """Pick min, median, max z-values and combine via Stouffer assuming independence.

    Provides a 3-point summary that captures the full spread of evidence.
    For n <= 3, falls back to Stouffer on all values (the summary would be
    the full set anyway).
    """
    if len(zvals) <= 3:
        return sum_and_re_scale_zvalues(zvals, rho=0.0)
    z_min = float(np.min(zvals))
    z_med = float(np.median(zvals))
    z_max = float(np.max(zvals))
    return sum_and_re_scale_zvalues(np.array([z_min, z_med, z_max]), rho=0.0)


def _combine_min_max_z(zvals):
    """Pick min and max z-values and combine via Stouffer assuming independence.

    A 2-point summary that captures the extreme spread of evidence.
    For n <= 2, falls back to Stouffer on all values.
    """
    if len(zvals) <= 2:
        return sum_and_re_scale_zvalues(zvals, rho=0.0)
    z_min = float(np.min(zvals))
    z_max = float(np.max(zvals))
    return sum_and_re_scale_zvalues(np.array([z_min, z_max]), rho=0.0)


def _combine_summed_z(zvals):
    """Classic Stouffer combination assuming full independence (rho=0).

    Unlike the Stouffer modes, this ignores any estimated ICC correction
    and always treats child z-values as independent.
    """
    return sum_and_re_scale_zvalues(zvals, rho=0.0)


def effective_icc(node, childs):
    """Return the design-effect correlation of node over the aggregated children."""
    rho_raw = getattr(node, "icc_rho_raw", None)
    if rho_raw is None:
        return getattr(node, "icc_correction", 0.0) or 0.0
    n = len(childs)
    if n < 2:
        return 0.0
    rho_surv = getattr(node, "icc_rho_survivor", rho_raw)
    n_s = sum(1 for c in childs if getattr(c, "residual_well_measured", False))
    pairs, pairs_s = n * (n - 1), n_s * (n_s - 1)
    return (pairs_s * rho_surv + (pairs - pairs_s) * rho_raw) / pairs


def sum_and_re_scale_zvalues(zvals, rho=0.0):
    """Combines multiple z-values into a single aggregated z-value using Stouffer's method.

    This implements Stouffer's Z-score method for meta-analysis: z-values are summed
    and divided by sqrt(n * DEFF) to account for both the number of tests and their
    correlation. The design effect DEFF = 1 + (n-1) * rho corrects for the fact that
    correlated z-values carry less independent information than n truly independent ones.
    The result is then rescaled back to a standard normal distribution.

    Args:
        zvals: Array or list of z-values to combine
        rho: Intraclass correlation (ICC) among the z-values. 0.0 assumes independence
             (classic Stouffer), higher values produce more conservative (less significant)
             combined z-values.

    Returns:
        float: Combined z-value following a standard normal distribution under the null
    """
    if len(zvals) == 1:
        return zvals[0]  # No aggregation needed for single values - avoids floating-point precision errors

    n = len(zvals)
    deff = 1.0 + (n - 1) * rho  # design effect: inflated variance due to intra-group correlation
    z_sum = sum(zvals)
    p_z = NormalDist(mu = 0, sigma = np.sqrt(n * deff)).cdf(z_sum)
    p_z = set_bounds_for_p_if_too_extreme(p_z)
    z_normed = NormalDist(mu = 0, sigma=1).inv_cdf(p_z) #this is just a re-scaling of the z-value to a standard normal distribution
    return z_normed

def transform_znormed_to_pval(z_normed):
    """Converts a z-score to a two-sided p-value.

    Args:
        z_normed: Z-score from a standard normal distribution

    Returns:
        float: Two-sided p-value. For z=0 returns 1.0, for large |z| returns small p-value.
    """
    return 2.0 * (1.0 - NormalDist().cdf(abs(z_normed))) #we take the abs of the z_normed (normed means it belongs to a ND(0,1)), which means the cdf will return values between 0.5 and 1, and closer to 1 with increasing z_normed.


def set_bounds_for_p_if_too_extreme(p_val):
    if p_val <aqvariables.MIN_PVAL:
        return aqvariables.MIN_PVAL
    elif p_val > 1-(aqvariables.MIN_PVAL):
        return 1- (aqvariables.MIN_PVAL)
    else:
        return p_val

def sum_ml_scores(ml_scores):
    abs_ml_scores = [abs(x) for x in ml_scores]
    return sum(abs_ml_scores)


def get_grouped_mainclust_leafs(child_nodes):
    grouped_leafs = []
    for child in child_nodes:
        child_leaves_mainclust = []
        types_previous_level = {x.type for x in child.children}
        for leafnode in child.leaves:#go through the leafs of each child
            if hasattr(leafnode, 'inclusion_levels') and not (leafnode.inclusion_levels[-1] in types_previous_level):
                continue
            child_leaves_mainclust.append(leafnode)
        if len(child_leaves_mainclust)>0:
            grouped_leafs.append(child_leaves_mainclust)
    return grouped_leafs

def select_median_fc_leafs(grouped_leafs):
    grouped_leafs_medianfc = []
    for leafs in grouped_leafs:
        grouped_leafs_medianfc.append(select_middle_leafs(leafs))

    return grouped_leafs_medianfc

def select_middle_leafs(leaf_group):
    leafs_fcsorted = sorted(leaf_group, key = lambda x : x.fc)
    if len(leafs_fcsorted) < 4:
        return leafs_fcsorted
    else:
        mid_index = len(leafs_fcsorted) // 2
        middle_elements = leafs_fcsorted[mid_index-1:mid_index+2]
        return middle_elements

def map_grouped_leafs_to_diffions(grouped_leafs, ionname2diffion):
    grouped_diffions = []
    for leafs in grouped_leafs:
        if aqvariables.PREFER_PRECURSORS_FOR_CLUSTERING:
            leafs = _subset_to_precursors(leafs)
        diffions = [ionname2diffion.get(x.name) for x in leafs]
        grouped_diffions.append(diffions)
    return grouped_diffions

def _subset_to_precursors(leafs):
    precursor_leafs =  [x for x in leafs if _leaf_is_precursor(x)]
    if len(precursor_leafs) == 0:
        return leafs
    else:
        return precursor_leafs

def _leaf_is_precursor(leaf):
    pattern = r'.*_PRECURSOR_\d+$'
    return bool(re.match(pattern, leaf.name))

def annotate_mainclust_leaves(childnode2clust):
    #annotate each leaf that has reached the current level with the level name, allows to visualize how the leafs are propagated
    for child in childnode2clust.keys():
        if childnode2clust.get(child)!=0:
            continue
        types_previous_level = {x.type for x in child.children}
        for leafnode in child.leaves:#annotate the leaves of each node, if they were included at this level
            if hasattr(leafnode, 'inclusion_levels'):

                if leafnode.inclusion_levels[-1] in types_previous_level: #only add a level if the previous level has also been included
                    leafnode.inclusion_levels.append(child.type)
            else:
                leafnode.inclusion_levels = [child.type]

def assign_cluster_number(type_node, childnode2clust):
    for node in type_node.children:
        if not node.is_included:
            continue
        clustid =  childnode2clust.get(node)
        node.cluster = clustid


def assign_clusterstats_to_type_node(type_node, childnode2clust):
    clust_nums = list(childnode2clust.values())
    type_node.num_clusters = len(set(clust_nums))
    type_node.num_mainclusts = sum([x==0 for x in clust_nums])
    type_node.frac_mainclust = type_node.num_mainclusts/len(clust_nums)


import scipy.stats
def assign_properties_to_base_ions(root_node, name2diffion, normed_c1, normed_c2):
    for leaf in root_node.leaves:
        log2intensities_c1 = normed_c1.ion2nonNanvals.get(leaf.name)
        log2intensities_c2 = normed_c2.ion2nonNanvals.get(leaf.name)
        diffion = name2diffion.get(leaf.name)
        leaf.fc = diffion.fc
        # if abs(leaf.fc) < 0.2:
        #     leaf.z_val = 0
        # else:
        leaf.z_val = diffion.z_val
        leaf.p_val = diffion.p_val  # Add missing p-value assignment
        #leaf.fcs = get_fcs_of_leaf(log2intensities_c1, log2intensities_c2)
        leaf.fraction_consistent = 1
        original_intensities_c1 = 2**(log2intensities_c1)
        original_intensities_c2 = 2**(log2intensities_c2)
        cv_c1 = scipy.stats.variation(original_intensities_c1)
        cv_c2 = scipy.stats.variation(original_intensities_c2)
        leaf.cv = np.mean([cv_c1, cv_c2])
        leaf.min_intensity = min(sum(original_intensities_c1)/len(original_intensities_c1), sum(original_intensities_c2)/len(original_intensities_c2))
        leaf.total_intensity = get_total_intensity_if_ms2_ion(leaf, original_intensities_c1, original_intensities_c2)
        leaf.min_reps = min(len(log2intensities_c1), len(log2intensities_c2))
        leaf.missingval = False


def get_total_intensity_if_ms2_ion(leaf, original_intensities_c1, original_intensities_c2):
    if leaf.parent.type == "ms1_isotopes":
        return 0
    else:
        return np.mean([sum(original_intensities_c1)/len(original_intensities_c1), sum(original_intensities_c2)/len(original_intensities_c2)])


def assign_total_intensity_from_all_ions(root_node):
    """Set the total intensity of every inner node to the sum over all its ions."""
    for node in anytree.PostOrderIter(root_node):
        if node.is_leaf:
            continue
        node.total_intensity = float(np.sum([child.total_intensity for child in node.children]))


def get_fcs_of_leaf(log2intensities_c1, log2intensity_c2):
    log2intensities_c1 = downsample_intensities_if_necessary(log2intensities_c1, 20)
    log2intensity_c2 = downsample_intensities_if_necessary(log2intensity_c2, 20)
    log2intensities_c1_reshaped = log2intensities_c1.reshape(-1, 1)
    fold_changes = (log2intensities_c1_reshaped - log2intensity_c2).flatten()
    return fold_changes


def downsample_intensities_if_necessary(intensities, max_num):
    if len(intensities) > max_num:
        rng = np.random.default_rng(42)  # Create a new random generator with the specified seed
        return rng.choice(intensities, max_num, replace=False)
    else:
        return intensities




def exchange_cluster_idxs(fclust_output_array):
    """The fcluster output assigns cluster numbers to the clustered elems, e.g. [1,2,1,2,2,2].
    This function here ensures that the numbers follow size of the cluster, e.g. [1,0,1,0,0,0]"""
    clustnum2count = {}
    for clustnum in fclust_output_array:
        clustnum2count[clustnum] = clustnum2count.get(clustnum, 0)+1
    clustnums = list(clustnum2count.keys())
    clustnums.sort(key = lambda x : clustnum2count.get(x), reverse= True)
    clustnum_old2clustnum_new = {clustnums[idx]: idx for idx in range(len(clustnums))}
    return [clustnum_old2clustnum_new.get(clustnum) for clustnum in fclust_output_array]


def get_fcs_ions(diffions):
    fcs = np.zeros(len(diffions))
    for idx in range(len(diffions)):
        fcs[idx] = np.nanmedian([ion.fc for ion in diffions[idx]])
    return fcs



import anytree
from anytree.exporter import JsonExporter
import alphaquant.utils.utils as aqutils

from numpy import int64
from anytree import Node, iterators

def export_condpairtree_to_json(condpair_node,  results_dir):
    """exports all base roots for a given condition pair to a json file"""
    condpairname = aqutils.get_condpairname(condpair_node.name)
    results_file = f"{results_dir}/{condpairname}.iontrees.json"

    j_exporter = JsonExporter(indent=2, sort_keys=True)
    filehandle = open(results_file, "w")
    j_exporter.write(condpair_node, filehandle)
    filehandle.close()


def get_condpair_node(list_of_protein_nodes, condpair):
    condpair_node = anytree.Node(condpair) #set the condpair as node and export the whole condpair as one tree
    condpair_node.type = "condpair"
    condpair_node.level = "condpair"
    for root in list_of_protein_nodes:
        root.parent = condpair_node
    remove_unnecessary_attributes(condpair_node, ["fcs"])
    return condpair_node


def remove_unnecessary_attributes(node, attributes_to_remove):
    for attr in attributes_to_remove:
        if hasattr(node, attr):
            delattr(node, attr)

    for child in node.children:
        remove_unnecessary_attributes(child, attributes_to_remove)



import os

def find_node_parent_at_level(node, level):
    if node.type == level:
        return node
    while node.parent is not None:
        node = node.parent
        if node.type == level:
            return node

# Cell

def check_if_node_is_included(node):
    while node.type != "gene":
        if node.cluster != 0:
            return False
        node = node.parent

    return True

def shorten_root_to_level(root, parent_level):
    for node in anytree.PreOrderIter(root):
        if node.level == parent_level:
            for child in node.children:
                child.children = tuple()
    return root



def get_parent2leaves_dict(protein):
    """Returns a dict that maps the parent node name to the names of the leaves of the parent node
    """
    parent2children = collections.defaultdict(list)
    for leave in protein.leaves:
        parent2children[leave.parent.name].append(leave.name)

    return dict(parent2children)

def find_max_depth( node, depth=0):
    if not node.children:
        return depth
    return max(find_max_depth(child, depth+1) for child in node.children)



def add_level_name_to_root(anynode):
    anynode.level = TYPE2LEVEL[anynode.type]
    for child in anynode.children:
        add_level_name_to_root(child)



def clone_tree(node):
    attrs = {k: v for k, v in node.__dict__.items() if not k.startswith("_")}

    cloned_node = anytree.Node(**attrs)

    for child in node.children:
        cloned_child = clone_tree(child)
        cloned_child.parent = cloned_node

    return cloned_node


def get_sorted_peptides_by_position_in_protein_seq(protein_node, protein_sequence):
    peptides = protein_node.children
    return sorted(peptides, key=lambda x: get_sequence_position(protein_sequence, aqutils.cut_trailing_parts_seqstring(x.name_reduced)))



def get_sequence_position(protein_seq, peptide_seq):
    return protein_seq.find(peptide_seq)


def get_sorted_peptides_by_cluster(protein_node):
    sorted_by_name = sorted(protein_node.children, key=lambda x: x.name)
    return sorted(sorted_by_name, key=lambda x: x.cluster)

def get_sorted_peptides_by_name(protein_node):
    return sorted(protein_node.children, key=lambda x: x.name)

def iterate_through_tree_levels_bottom_to_top(root_node):
    nodes_by_level = list(LevelOrderGroupIter(root_node))
    for level_nodes in reversed(nodes_by_level):
        yield level_nodes
