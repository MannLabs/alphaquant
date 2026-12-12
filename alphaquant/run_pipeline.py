import os
import re
import pathlib
import pandas as pd
from itertools import combinations
from typing import Dict, Optional, List, Tuple, Union
import pandas as pd

import alphaquant.diffquant.diffutils as aq_diffquant_utils
import alphaquant.utils.utils as aq_utils

import alphaquant.ptm.ptmsite_mapping as aqptm
import multiprocess
import alphaquant.config.variables as aqvariables
import alphaquant.quant_reader.config_dict_loader as config_dict_loader
config_dict_loader.INTABLE_CONFIG = os.path.join(pathlib.Path(__file__).parent.absolute(), "./config/quant_reader_config.yaml")

import alphaquant.classify.ml_info_table as aq_ml_info_table
import alphaquant.quant_reader.quant_reader_manager as abquantreader
import alphaquant.tables.alphadia_reader as aq_table_alphadiareader
import alphaquant.diffquant.condpair_analysis as aqcondpair
import alphaquant.cluster.cluster_ions as aqclust_ions
import alphaquant.multicond.median_condition_creation as aqmediancreation
import alphaquant.multicond.median_condition_analysis as aqmediancond
import alphaquant.tables.misctables as aq_tablewriter_misc

import logging
import shutil
LOGGER = logging.getLogger(__name__)



def resolve_cluster_thresholds(cluster_thresholds_per_level: Optional[Dict[str, float]],
                               cluster_threshold_ion_type: Optional[float]) -> Dict[str, float]:
    """Return the clustering thresholds of all levels below the gene level."""
    overrides = dict(cluster_thresholds_per_level or {})
    if cluster_threshold_ion_type is not None:
        if "ion_type" in overrides:
            raise ValueError("set the ion_type threshold either via cluster_threshold_ion_type or via "
                             "cluster_thresholds_per_level['ion_type'], not both")
        overrides["ion_type"] = cluster_threshold_ion_type
    return aqclust_ions.resolve_level2pvalthresh(overrides)


class ConfigOfRunPipeline:
    """Stores all the parameters given to the "run_pipeline" function"""
    def __init__(self, locals):
        for k, v in locals.items():
            setattr(self, k, v)


def run_pipeline(input_file: str,
                samplemap_file: Optional[str] = None,
                samplemap_df: Optional[pd.DataFrame] = None,
                modification_type: Optional[str] = None,
                input_type_to_use: Optional[str] = None,
                results_dir: str = "./results",
                multicond_median_analysis: bool = False,
                condpairs_list: Optional[List[Tuple[str, str]]] = None,
                file_has_alphaquant_format: bool = False,
                min_valid_values: Union[int, str] = "auto",
                valid_values_filter_mode: str = "both", #options: "either", "both", "per_condition"
                min_valid_values_c1: int = 0,
                min_valid_values_c2: int = 0,
                min_num_ions: int = 1,
                minpep: int = 1,
                organism: Optional[str] = None,
                cluster_threshold_pval: float = 0.001,
                cluster_threshold_ion_type: Optional[float] = None,
                cluster_thresholds_per_level: Optional[Dict[str, float]] = None,
                cluster_threshold_fcfc: float = 0,
                fcdiff_cutoff_clustermerge = 0.5,
                use_ml: bool = True,
                residual_decorrelation_tolerance: float = 0.08,
                residual_decorrelation_min_keep: int = 1,
                residual_decorrelation_cutoff_grid: Optional[List[float]] = None,
                median_on_collapse: bool = True,
                residual_deff_correction: bool = True,
                residual_deff_gate_tolerance: Optional[float] = 0.05,
                residual_deff_smalln_total: int = 8,
                residual_missing_values: str = "pairwise",
                residual_fewpep_correction: Optional[bool] = None,
                residual_t_reference: bool = True,
                residual_mixture_correction: bool = False,
                residual_decorr_corr_mode: str = "cap",
                residual_decorr_corr_cap: int = 10,
                max_peptides_per_protein: Optional[int] = None,
                aggregation_mode: Union[str, dict] = "stouffer_decorrelation",
                take_median_ion: bool = True,
                perform_ptm_mapping: bool = False,
                 perform_phospho_inference: bool = False,
                 enable_experimental_ptm_counting_statistics: bool = False,
                 ptm_fragment_selection: bool = False,
                outlier_correction: bool = True,
                outlier_correction_factor: float = 1.0,
                normalize: bool = True,
                use_iontree_if_possible: bool = True,
                write_out_results_tree: bool = True,
                write_base_ions: bool = False,
                use_multiprocessing: bool = False,
                runtime_plots: bool = True,
                volcano_fdr: float = 0.05,
                volcano_fcthresh: float = 0.5,
                annotation_columns: Optional[List[str]] = None,
                protein_subset_for_normalization_file: Optional[str] = None,
                normalization: str = "median",
                protnorm_peptides: bool = True,
                peptides_to_exclude_file: Optional[str] = None,
                reset_progress_folder: bool = False,
                peptide_outlier_filtering: bool = True,
                max_n_fragments: Optional[int] = None,
                ion_outlier_mad_threshold: Optional[float] = None,
                classic_fragment_outlier_filtering: bool = False,
                split_ion_backgrounds: bool = True,
                use_variance_predictor: bool = False,
                num_bg_contexts: int = 10,
                ion_test_method: str = 'diffdist',
                summarization_nodes: Optional[List[str]] = None,
                minrep_both: Optional[int] = None, #deprecated
                minrep_either: Optional[int] = None, #deprecated
                minrep_c1: Optional[int] = None, #deprecated
                minrep_c2: Optional[int] = None, #deprecated
                median_normalization: Optional[bool] = None, #deprecated
                ) -> None:
    """Run differential analyses following the AlphaQuant pipeline. This function processes proteomics data through multiple steps including
        preprocessing, if applicable PTM site mapping, if applicable median condition creation, normalization, statistical testing, visualizations
        and writing of results tables.

    Args:
    input_file (str): Proteomics results file from a search engine (e.g., DIA-NN, Spectronaut, AlphaDIA). Required.
    samplemap_file (str): Path to TSV file mapping samples to conditions. Required if samplemap_df not provided.
    samplemap_df (pandas.DataFrame): DataFrame mapping samples to conditions. Required if samplemap_file not provided.
    modification_type (str): For PTM analysis, specifies the modification type (e.g., '[Phospho (STY)]' for Spectronaut). Required if perform_ptm_mapping is True.
    input_type_to_use (str): Type of quantitative information to extract from results table. See intable.config for options.
    results_dir (str): Output directory for analysis results. Defaults to "./results".
    multicond_median_analysis (bool): Whether to compare all conditions to a median condition. Defaults to False.
    condpairs_list (list): Specific condition pairs to compare. If None, performs all pairwise comparisons.
    file_has_alphaquant_format (bool): Whether the input file is already in AlphaQuant matrix format. Defaults to False.
    min_valid_values (int | str): Minimum number of valid values per condition. "auto" (default): 2/3 of the
        larger condition, rounded up, capped at each condition's size.
    valid_values_filter_mode (str): Strategy for filtering based on valid values. Options:
        - "either": Include features that have at least 'min_valid_values' valid values in at least one condition (counting statistics).
        - "both" (default): Include only features that have at least 'min_valid_values' valid values in all conditions.
        - "per_condition": Include only features that have at least 'min_valid_values_c1' valid values in condition 1 and 'min_valid_values_c2' valid values in condition 2.
    min_valid_values_c1 (int): Minimum number of valid values required specifically in condition 1.
    min_valid_values_c2 (int): Minimum number of valid values required specifically in condition 2.
    min_num_ions (int): Minimum number of ions required per peptide. Defaults to 1.
    minpep (int): Minimum number of peptides required per protein. Defaults to 1.
    organism (str): Organism name for PTM mapping (e.g., 'human', 'mouse'). Required if perform_ptm_mapping is True.
    cluster_threshold_pval (float): P-value threshold for statistical clustering at the protein/gene level. Defaults to 0.001.
    cluster_threshold_ion_type (float): P-value threshold for clustering at the fragment/MS1 isotope (ion_type) level;
        shorthand for cluster_thresholds_per_level={"ion_type": value}. Defaults to None (level default 0.01).
    cluster_thresholds_per_level (dict): P-value thresholds for the clustering below the protein/gene level, {level: threshold}
        for any subset of the levels; levels not given keep their defaults (alphaquant.cluster.cluster_ions.LEVEL2PVALTHRESH):
        - "ion_type" (0.01): the ions of one type, e.g. the fragments of a precursor
        - "mod_seq_charge" (0.01): the ion types (fragments, MS1, precursor) of one charged precursor
        - "mod_seq" (1e-20): the charge states of one modified peptide
        - "seq" (0.2): the modification forms of one peptide
        Children are split if their similarity p-value is below the threshold. Defaults to None.
    cluster_threshold_fcfc (float): Fold change threshold for clustering. Defaults to 0.
    fcdiff_cutoff_clustermerge (float): Fold change difference cutoff for merging peptide clusters. Defaults to 0.5.
    use_ml (bool): Enable machine learning analysis. Defaults to True.
    residual_decorrelation_tolerance (float): Maximum allowed one-sided excess-CDF distance between corrected and null sibling-correlation distributions. Defaults to 0.08.
    residual_decorrelation_min_keep (int): Minimum number of children to retain per parent during residual decorrelation pruning. Defaults to 1.
    residual_decorrelation_cutoff_grid (list[float] | None): Correlation cutoffs
        scanned (loose->tight) during residual-decorrelation pruning. None (default)
        uses the built-in grid, which runs from 1.0 down to -1.0 in steps of 0.1.
        The negative part is only reached when no cutoff meets the tolerance; the
        tightest value is then used, which prunes a parent all the way down to
        residual_decorrelation_min_keep children. Pass a shorter grid (e.g.
        [1.0, 0.9, ..., 0.1]) to bound how aggressively siblings can be dropped,
        at the cost of leaving survivors correlated up to the last cutoff.
    median_on_collapse (bool): When residual-decorrelation pruning collapses a
        parent to a single surviving child, aggregate that parent via the MEDIAN
        of ALL its eligible children's z-values (a shared-signal estimate for
        near-duplicate siblings) instead of reporting the lone survivor. Applied
        at every tree level, but only to parents that pruning actually collapsed:
        it requires exactly one surviving child and more than one eligible child,
        so on data where pruning drops nothing it affects no nodes. Recovers
        within-group evidence lost when highly correlated siblings are pruned to
        one. Defaults to True.
    residual_deff_correction (bool): When True, residual decorrelation measures the
        mean pairwise correlation among each parent's SURVIVING children and applies
        it as a Stouffer design effect (deff=1+(n-1)*rho) during aggregation. This
        corrects the homogeneous between-child correlation that pruning cannot remove
        (no droppable subset). Two restrictions make it a no-op on well-calibrated
        data: it is applied ONLY at the between-peptide (gene->seq) level, which is
        where the shared protein-level random effect lives, and only when that
        level's pre-pruning distance exceeded residual_deff_gate_tolerance. If
        peptides are no more correlated than the shuffle null to begin with, the
        gate stays closed, rho remains 0.0 and aggregation is unchanged. When the
        gate opens, a single level-wide excess rho (mean survivor correlation minus
        the shuffle-null mean, clipped at zero once on the level mean rather than
        per parent, to avoid rectifying per-parent noise into a positive bias) is
        applied to every parent at that level. Defaults to True.
    residual_deff_gate_tolerance (float | None): Excess-CDF distance above which the deff
        correction switches on, independent of residual_decorrelation_tolerance. None ties
        it back to that tolerance (the old coupled behaviour). Defaults to 0.05.
    residual_deff_smalln_total (int): Total-sample threshold below which
        residual_deff_correction sources its rho from the RAW, pre-pruning peptide
        correlations (cutoff 1.0) pooled across the dataset instead of from the
        surviving children. At very low replicate counts the per-dataset correlation
        is not measurable, so pruning cannot reliably remove it and the survivor rho
        falsely reads ~0 while the true between-peptide correlation still leaks into
        the Stouffer sum (a balanced 3v3 design then runs anti-conservative). The raw
        pooled estimate is stable at any replicate count. Set to 0 to disable the
        fallback and always use survivor correlations. Defaults to 8.
    residual_missing_values (str): "pairwise" (default) computes sibling correlations on shared samples;
        "complete_case" uses only children without missing values.
    residual_fewpep_correction (bool): Protein-level variance inflation for proteins with at most three surviving
        peptides. Defaults to None, which resolves to True, except in PTM mode (perform_ptm_mapping or ptm_fragment_selection).
    residual_t_reference (bool): For small designs (n_total <= residual_deff_smalln_total), read the protein p-value
        from a t distribution with empirical-Bayes degrees of freedom. Defaults to True.
    residual_mixture_correction (bool): Fit a two-group mixture on the per-protein cross-peptide residual correlation and
        give a clearly separated, strongly correlated group its own design effect. Defaults to False.
    residual_decorr_corr_mode (str): Budget for how many samples the sibling-correlation
        estimate may use. "cap" (default) keeps at most residual_decorr_corr_cap
        columns from EACH condition, chosen deterministically and evenly spaced so
        both conditions stay represented; the correlation is then never estimated
        from more than ~2*cap samples, which keeps pruning aggressiveness from
        growing with sample count. Any other value (e.g. "off") uses all samples.
    residual_decorr_corr_cap (int): Maximum number of columns per condition used for
        the sibling-correlation estimate when residual_decorr_corr_mode is "cap".
        Defaults to 10.
    max_peptides_per_protein (int | None): Cap on the number of peptides used per
        protein during peptide outlier filtering; when exceeded, only the peptides
        with z-values closest to the median are kept. Only effective when
        peptide_outlier_filtering is True. None (default) means no cap.
    aggregation_mode (str | dict): Strategy for combining child z-values at the fragment/MS1 level
        (where ions show intra-group dependencies). Higher levels always use Stouffer.
        Can be a single string (applied to all dependent levels) or a dict mapping node types
        to modes (e.g. ``{"frgion": "min_median_max_z", "ms1_isotopes": "median_z"}``).
        - "stouffer_decorrelation" (default): Stouffer's method after residual-decorrelation pruning.
        - "mean_z": Arithmetic mean of z-values (conservative, treats children as one measurement).
        - "median_z": Median z-value (robust to outlier children).
        - "min_median_max_z": Combine min, median, max z-values assuming independence (3-point summary).
        - "min_max_z": Combine min, max z-values assuming independence (2-point summary).
        - "summed_z": Classic Stouffer assuming independence (rho=0, ignores ICC correction).
    take_median_ion (bool): Use median-centered fragment ions for peptide comparisons. Defaults to True.
    perform_ptm_mapping (bool): Enable PTM site mapping analysis. Defaults to False.
    perform_phospho_inference (bool): Enable phosphorylation-prone region annotation. Defaults to False.
    enable_experimental_ptm_counting_statistics (bool): Allow experimental PTM counting statistics with "either" mode or zero min_valid_values. Defaults to False.
    ptm_fragment_selection (bool): If True, enable PTM-oriented fragment selection in clustering.
    outlier_correction (bool): Enable outlier correction in differential testing. Defaults to True.
    outlier_correction_factor (float): Multiplicative factor for the outlier correction scaling.
        Values > 1.0 make the correction more aggressive (more conservative p-values),
        values < 1.0 make it less aggressive. Only effective when outlier_correction is True. Defaults to 1.0.
    normalize (bool): Enable sample and condition normalization. Defaults to True.
    use_iontree_if_possible (bool): Use ion tree structure when available. Defaults to True.
    write_out_results_tree (bool): Write results in hierarchical tree format. Defaults to True.
    write_base_ions (bool): Write base ion level results table. Defaults to False.
    use_multiprocessing (bool): Enable parallel processing. Defaults to False.
    runtime_plots (bool): Generate diagnostic plots including volcanos. Defaults to True.
    volcano_fdr (float): FDR cutoff for volcano plot significance. Defaults to 0.05.
    volcano_fcthresh (float): Fold change threshold for volcano plot significance. Defaults to 0.5.
    annotation_columns (list): Additional columns to include in output tables.
    protein_subset_for_normalization_file (str): File specifying proteins to use for normalization.
    normalization (str): Shift between conditions: "median" (default) or "mode" of the fold-change distribution
        (median if mode and median differ by < 0.05 or < 100 features).
    median_normalization (bool): Deprecated, use normalization.
    protnorm_peptides (bool): Enable protein-level peptide normalization. Defaults to True.
    peptides_to_exclude_file (str): File listing peptides to exclude (e.g., shared between species).
    reset_progress_folder (bool): Clear and recreate the progress folder. Defaults to False.
        peptide_outlier_filtering (bool): Enable few peptides per protein filtering for statistical outlier correction. When True, filters outlier peptides based on significance distribution within the protein/gene. Defaults to True.
    max_n_fragments (int or None): Maximum number of fragment ions to keep per peptide when aggregating.
        When set, only the fragments with z-values closest to the median are retained; the rest are
        discarded. None (default) means no limit.
    ion_outlier_mad_threshold (float or None): MAD-based outlier threshold for base ion z-values.
        When set, ions whose z-value deviates more than ``threshold * MAD`` from the sibling median
        are removed before aggregation (requires >= 4 siblings; always keeps >= 2). None (default)
        disables this filter. Typical values: 2.5 – 3.0.
    classic_fragment_outlier_filtering (bool): Use the legacy fragment outlier filter that keeps only
        the 4 most central fragment ions (by z-value) when a peptide has more than 4 fragments.
        Applied after MAD / max_n_fragments filtering. Defaults to False.
    split_ion_backgrounds (bool): Build separate empirical background distributions for fragment ions
        and MS1 isotopes instead of pooling them together. Defaults to True. Applies to the per-ion
        differential tests; the FCFC clustering uses backgrounds pooled over all ion types.
    use_variance_predictor (bool): Use a linear regression model to predict
        ion variance from quality metrics (e.g. Cscore, ShapeQualityScore) for
        sorting ions before background partitioning. When False, ions are sorted
        by median intensity instead. Defaults to False.
    num_bg_contexts (int): Number of overlapping windows used to partition
        ions into empirical background distributions. Higher values create
        more fine-grained intensity-dependent backgrounds. Defaults to 10.
    ion_test_method (str): Ion-level test to compute ion statistics. Options:
        - "diffdist" (default): Use empirical background distributions (DifferentialIon).
        - "ttest": Use Welch two-sample t-test (DifferentialIonTTest), p→z via cached fast inversion.
    summarization_nodes (list[str]): Node types at which to sum child intensities
        before differential analysis. For each specified node type the base-ion
        leaves are collected and their linear intensities summed per replicate.
        Ion types (frgion, ms1_isotopes, precursor) are never mixed.
        Examples: ``["frgion"]`` sums fragments per precursor;
        ``["frgion", "ms1_isotopes"]`` sums both; ``["mod_seq_charge"]`` sums
        everything per precursor (split by ion type). Defaults to None (no
        summarization).
    """
    LOGGER.info("Starting AlphaQuant")

    if summarization_nodes is None:
        summarization_nodes = []

    #########################################################
    # TODO: this backwards compatibility can be removed beginning of 2026
    # to ensure backwards compatibility: in case the minrep paramters are set, we need to convert them to the min_valid_values and valid_values_filter_mode parameters
    if minrep_both is not None:
        min_valid_values = minrep_both
        valid_values_filter_mode = "both"
        LOGGER.warning("you set the parameter 'minrep_both', which is deprecated. Please use 'min_valid_values' and 'valid_values_filter_mode' instead.")
    if minrep_either is not None:
        min_valid_values = minrep_either
        valid_values_filter_mode = "either"
        LOGGER.warning("you set the parameter 'minrep_either', which is deprecated. Please use 'min_valid_values' and 'valid_values_filter_mode' instead.")
    if minrep_c1 is not None and minrep_c2 is not None:
        min_valid_values_c1 = minrep_c1
        min_valid_values_c2 = minrep_c2
        valid_values_filter_mode = "per_condition"
        LOGGER.warning("you set the parameter 'minrep_c1' and 'minrep_c2', which is deprecated. Please use 'min_valid_values_c1' and 'min_valid_values_c2' instead.")
    #########################################################
    if median_normalization is not None:
        normalization = "median" if median_normalization else "mode"
        LOGGER.warning(f"you set the parameter 'median_normalization', which is deprecated. Please use normalization='{normalization}' instead.")
    if normalization not in ("median", "mode"):
        raise ValueError(f"normalization must be 'median' or 'mode', got {normalization!r}")

    cluster_thresholds_per_level = resolve_cluster_thresholds(cluster_thresholds_per_level, cluster_threshold_ion_type)



    input_file_original = input_file
    check_input_consistency(input_file_original, samplemap_file, samplemap_df)

    if samplemap_df is None:
        samplemap_df = aq_diffquant_utils.load_samplemap(samplemap_file)

    # Handle pre-formatted files
    if file_has_alphaquant_format:
        LOGGER.info("Input file is already in AlphaQuant format. Skipping reformatting.")
        input_file_reformat = input_file_original
        input_type = input_type_to_use if input_type_to_use is not None else "generic_preformatted"
        annotation_file = None
        use_ml = False
        variance_predictor_cols = None
    else:
        create_progress_folder_if_applicable(input_file_original, reset_progress_folder)
        input_type, config_dict, _ = config_dict_loader.get_input_type_and_config_dict(input_file_original, input_type_to_use)
        annotation_file = load_annotation_file(input_file_original, input_type, annotation_columns)
        use_ml = check_if_table_supports_ml(config_dict) & use_ml
        variance_predictor_cols = config_dict.get("variance_predictor_cols", None)
        aqvariables.set_input_config(input_type, config_dict)

    if perform_ptm_mapping and not file_has_alphaquant_format:
        if modification_type is None:
            raise Exception("modification_type is None, but perform_ptm_mapping is True. Please set perform_ptm_mapping to False or specify modification_type.")
        if (valid_values_filter_mode == "either") and not enable_experimental_ptm_counting_statistics:
            LOGGER.warning("For PTM mapping analysis, using valid_values_filter_mode='either' with counting statistics is currently experimental and may produce unreliable results. Setting to 'both' instead for stability. If you'd like to use 'either' mode anyway, set enable_experimental_ptm_counting_statistics=True.")
            valid_values_filter_mode = "both"
        if (min_valid_values_c1 == 0 or min_valid_values_c2 == 0) and not enable_experimental_ptm_counting_statistics:
            LOGGER.warning("For PTM mapping analysis, using min_valid_values_c1=0 or min_valid_values_c2=0 with counting statistics is currently experimental and may produce unreliable results. Setting minimum value to 2 instead for stability. If you'd like to keep the original values, set enable_experimental_ptm_counting_statistics=True.")
            if min_valid_values_c1 == 0:
                min_valid_values_c1 = 2
            if min_valid_values_c2 == 0:
                min_valid_values_c2 = 2

        input_file_reformat = load_ptm_input_file(input_file = input_file_original, input_type_to_use = "spectronaut_ptm_fragion", results_dir = results_dir, samplemap_df = samplemap_df, modification_type = modification_type, organism = organism)
        if use_ml:
            ml_input_file = load_ml_info_file(input_file_original, input_type, modification_type)

    elif "fragment_precursorfiltered.matrix" in input_file_original:
        alphadia_tableprocessor = aq_table_alphadiareader.AlphaDIAFragTableProcessor(input_file_original)
        input_file_reformat = alphadia_tableprocessor.input_file_reformat
        if use_ml:
            ml_input_file = alphadia_tableprocessor.ml_info_file
    elif not file_has_alphaquant_format:
        input_file_reformat = load_input_file(input_file_original, input_type)
        if use_ml:
            ml_input_file = load_ml_info_file(input_file_original, input_type)

    if peptides_to_exclude_file is not None:
        remove_peptides_to_exclude_from_input_file(input_file_reformat, peptides_to_exclude_file)

    if multicond_median_analysis:
        condpairs_list = aqmediancreation.get_all_conds_relative_to_median(samplemap_df)
        median_manager = aqmediancreation.MedianConditionManager(input_file_reformat, samplemap_file) #writes median condition to input file and samplemap file and overwrites the formatted input and samplemap file
        input_file_reformat = median_manager.input_filename_adapted
        samplemap_df = median_manager.samplemap_df_extended
        del median_manager #delete the object as it needs not be in the runconfig

    aqvariables.determine_variables(input_file_reformat, input_type)
    aqvariables.set_peptide_outlier_filtering(peptide_outlier_filtering)
    aqvariables.set_median_on_collapse(median_on_collapse)
    aqvariables.set_residual_deff_correction(residual_deff_correction)
    aqvariables.set_residual_deff_gate_tolerance(residual_deff_gate_tolerance)
    aqvariables.set_residual_deff_smalln_total(residual_deff_smalln_total)
    aqvariables.set_residual_missing_values(residual_missing_values)
    if residual_fewpep_correction is None:
        residual_fewpep_correction = not (perform_ptm_mapping or ptm_fragment_selection)
        if not residual_fewpep_correction:
            LOGGER.info("PTM mode: few-peptide correction off by default (residual_fewpep_correction=False)")
    aqvariables.set_residual_protein_adjustments(residual_fewpep_correction, residual_t_reference,
                                                 residual_mixture_correction)
    aqvariables.set_residual_decorr_corr_mode(residual_decorr_corr_mode)
    aqvariables.set_residual_decorr_corr_cap(residual_decorr_corr_cap)
    aqvariables.set_max_peptides_per_protein(max_peptides_per_protein)
    aqvariables.set_outlier_correction_factor(outlier_correction_factor)
    aqvariables.NUM_BG_CONTEXTS = num_bg_contexts
    # Configure PTM-specific fragment selection: enabled if either PTM mapping is performed or explicit flag is set
    aqvariables.set_ptm_fragment_selection(perform_ptm_mapping or ptm_fragment_selection)
    aqvariables.set_max_n_fragments(max_n_fragments)
    aqvariables.set_ion_outlier_mad_threshold(ion_outlier_mad_threshold)
    aqvariables.set_classic_fragment_outlier_filtering(classic_fragment_outlier_filtering)

    #use runconfig object to store the parameters
    runconfig = ConfigOfRunPipeline(locals()) #all the parameters given into the function are transfered to the runconfig object! The runconfig is then used as the input for the run_analysis functions

    #store method parameters for reproducibility
    aq_diffquant_utils.remove_old_method_parameters_file_if_exists(results_dir)
    aq_diffquant_utils.store_method_parameters(locals(), results_dir)


    if condpairs_list == None:
        conds = samplemap_df["condition"].unique()
        conds = sorted(conds)
        condpairs_list = combinations(conds, 2)

    num_cores = get_num_cores_to_use(use_multiprocessing)

    if num_cores == 1:
        run_analysis_singleprocess(condpair_combinations=condpairs_list, runconfig=runconfig)

    else:
        run_analysis_multiprocess(condpair_combinations=condpairs_list, runconfig=runconfig, num_cores=num_cores)

    if multicond_median_analysis:
        aqmediancond.analyze_and_write_median_condition_results(results_dir)


def check_input_consistency(input_file, samplemap_file, samplemap_df):
    if input_file is None:
        raise Exception("no input file!")
    if samplemap_file is None and samplemap_df is None:
        raise Exception("Samplemap is missing!")
    return True

def create_progress_folder_if_applicable(input_file, reset_progress_folder):
    progress_folder = os.path.join(os.path.dirname(input_file), "progress")
    if not os.path.exists(progress_folder):
        os.makedirs(progress_folder)
    elif reset_progress_folder:
        shutil.rmtree(progress_folder)
        os.makedirs(progress_folder)


def load_ptm_input_file(input_file, input_type_to_use, results_dir, samplemap_df, modification_type, organism):
    reformatted_input_filename = aq_utils.get_progress_folder_filename(input_file, f".ptmsite_mapped.tsv.{input_type_to_use}.aq_reformat.tsv", remove_extension=True)
    if os.path.exists(reformatted_input_filename):#in case there already is a reformatted file, we don't need to reformat it again
        LOGGER.info(f"Reformatted input file already exists. Using reformatted file of type {input_type_to_use}")
        return reformatted_input_filename
    else:
        ptm_mapped_file = write_ptm_mapped_input(input_file, results_dir, samplemap_df, modification_type, organism)
        return load_input_file(ptm_mapped_file, input_type_to_use)

def write_ptm_mapped_input(input_file, results_dir, samplemap_df, modification_type, organism = "human"):
    try:
        aqptm.assign_dataset_inmemory(input_file = input_file, results_dir=results_dir, samplemap_df=samplemap_df, modification_type=modification_type, organism=organism)
    except Exception as e:
        LOGGER.error(f"PTM mapping in memory failed with error: {e}. Trying out-of-core approach with dask.")
        aqptm.assign_dataset_chunkwise(input_file = input_file, results_dir=results_dir, samplemap_df=samplemap_df, modification_type=modification_type, organism=organism)
    mapped_df = pd.read_csv(f"{results_dir}/ptm_ids.tsv", sep = "\t")
    ptm_mapped_file = aqptm.merge_ptmsite_mappings_write_table(input_file, mapped_df, modification_type)
    return ptm_mapped_file


def load_input_file(input_file, input_type):
    reformatted_input_filename = aq_utils.get_progress_folder_filename(input_file, f".{input_type}.aq_reformat.tsv", remove_extension=False)
    if os.path.exists(reformatted_input_filename):#in case there already is a reformatted file, we don't need to reformat it again
        LOGGER.info(f"Reformatted input file already exists. Using reformatted file of type {input_type}")
        return reformatted_input_filename
    else:
        reformatted_input_file_initial = abquantreader.reformat_and_save_input_file(input_file, input_type_to_use = input_type, use_alphaquant_format=True)
        shutil.move(reformatted_input_file_initial, reformatted_input_filename)

    return reformatted_input_filename



def load_annotation_file(input_file, input_type, annotation_columns):
    annotation_filename = aq_utils.get_progress_folder_filename(input_file, f".annotation.tsv")
    if os.path.exists(annotation_filename):#in case there already is a reformatted file, we don't need to reformat it again
        LOGGER.info(f"Annotation file already exists. Using annotation file of type {input_type}")
        return annotation_filename
    else:
        return aq_tablewriter_misc.AnnotationFileCreator(input_file, input_type, annotation_columns).annotation_filename

def check_if_table_supports_ml(config_dict):
    is_longtable = config_dict["format"] == "longtable"
    ml_level_charge = config_dict["ml_level"] == "CHARGE"
    return is_longtable and ml_level_charge

def load_ml_info_file(input_file, input_type, modification_type = None):
    ml_info_filename = aq_utils.get_progress_folder_filename(input_file, f".ml_info_table.tsv.zip")
    old_ml_info_filename = aq_utils.get_progress_folder_filename(input_file, f".ml_info_table.tsv")
    if os.path.exists(ml_info_filename):#in case there already is a reformatted file, we don't need to reformat it again
        LOGGER.info(f"ML info file already exists. Using ML info file of type {input_type}")
        return ml_info_filename
    elif os.path.exists(old_ml_info_filename):
        LOGGER.info(f"Uncompressed ML info file already exists. Using ML info file of type {input_type}")
        return old_ml_info_filename
    else:
        return aq_ml_info_table.MLInfoTableCreator(input_file, input_type, modification_type).ml_info_filename


def remove_peptides_to_exclude_from_input_file(input_file, peptides_to_exclude_file):
    df_input = pd.read_csv(input_file, sep = "\t")
    peptides_to_exclude = set(pd.read_csv(peptides_to_exclude_file, sep = "\t")["peptide"].tolist())
    pattern = r"SEQ_([A-Za-z0-9]+)_?"
    try:
        df_input["peptide"] = [re.search(pattern, peptide).group(1) for peptide in df_input[aqvariables.QUANT_ID]]
    except:
        raise Exception("parsing of peptide sequence from QUANT_ID failed. The QUANT_ID column should contain the peptide sequence in the format SEQ_<peptide>_")

    not_in_peptides_to_exclude = ~df_input["peptide"].isin(peptides_to_exclude)
    df_input = df_input[not_in_peptides_to_exclude]
    df_input = df_input.drop(columns = ["peptide"])
    df_input.to_csv(input_file, sep = "\t", index = False)
    num_removed = len(not_in_peptides_to_exclude) - len(df_input.index)
    LOGGER.info(f"Excluded {num_removed} shared-species entries from input file")



def get_num_cores_to_use(use_multiprocessing):
    num_cores = multiprocess.cpu_count() if use_multiprocessing else 1
    return min(num_cores, 10)

def run_analysis_singleprocess(condpair_combinations, runconfig):

    for condpair in condpair_combinations:
        aqcondpair.analyze_condpair(runconfig=runconfig, condpair=condpair)

def run_analysis_multiprocess(condpair_combinations, runconfig, num_cores):

    with multiprocess.Pool(num_cores) as pool:

        pool.map(lambda condpair :

        aqcondpair.analyze_condpair(runconfig= runconfig, condpair = condpair)

        ,condpair_combinations)
