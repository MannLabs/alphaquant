"""Residual decorrelation: remove correlated siblings before z-score aggregation.

Overview
--------
When AlphaQuant aggregates child nodes (e.g. peptides → protein, fragments →
peptide) using Stouffer's method, inflated sibling correlations bias the
combined z-score upward.  This module identifies and prunes the most
correlated children at every level of the ion tree so that the surviving
set's pairwise correlation distribution matches a condition-shuffled null.

Algorithm
---------
1. **Residual computation** (``attach_lm_residuals``):
   For every base ion the within-condition mean intensity is subtracted,
   yielding condition-mean residuals.  Residuals for higher-level nodes are
   the row-wise mean of their children's residuals, propagated bottom-up.
   These residuals capture shared technical variation independently of the
   fold-change signal.

2. **Per-parent precomputation** (``_build_parent``, ``ParentPrecompute``):
   For each parent node at a given level the children's residual vectors are
   stacked into a matrix and a Pearson correlation matrix ``C`` is computed.
   A greedy removal order is then computed once: at each step the child with
   the highest mean pairwise correlation to the surviving set is removed.
   The maximum pairwise correlation after each removal is stored as
   ``max_r_trajectory``, making it cheap to replay any cutoff later via
   ``survivors_at``.

3. **Null distribution** (``_cross_parent_shuffle_null``):
   Rows are permuted across parents (cross-parent shuffle) to produce a
   baseline that represents what sibling correlations look like when children
   are exchanged between unrelated proteins.

4. **Level sweep** (``run_level_sweep``):
   A grid of correlation cutoffs (default 1.0 → 0.1) is scanned.  For each
   cutoff the surviving correlation values across all parents are collected
   and compared to the null via a one-sided excess-CDF distance ``D``
   (``_excess_cdf_distance``): the maximum over all ``r`` of
   ``F_null(r) − F_corrected(r)``, i.e. how much the corrected distribution
   still exceeds the null.  The lowest cutoff with ``D ≤ tolerance`` is
   chosen.  If none qualifies the tightest cutoff is used regardless.

5. **Application** (``apply_residual_decorrelation``):
   Main entry point.  Runs steps 1–4 for every ``LEVEL_PAIRS`` pair, marks
   pruned children with ``node.exclude_residual_decorrelation = True``, then
   re-aggregates node statistics bottom-up with the decorrelation-aware
   aggregation mode.

Structure
---------
Data classes
    ParentPrecompute   – precomputed correlation matrix + removal trajectory
    LevelSweepResult   – outcome of one level sweep (cutoffs, distances, traces)

Internal helpers
    _node_matches_level          – type-string → node matching
    _build_parent                – build ParentPrecompute for one parent node
    _pair_rs_from_C              – extract upper-triangle r values given survivors
    _cross_parent_shuffle_null   – permutation-based null distribution
    _aggregate_pair_rs           – collect r values across parents at a cutoff
    _excess_cdf_distance         – one-sided CDF distance metric

Public API
    attach_lm_residuals          – attach within-condition residuals to tree nodes
    run_level_sweep              – sweep cutoffs for one (parent, child) level pair
    apply_residual_decorrelation – orchestrate the full pipeline (main entry point)
    plot_level_sweep_cdfs        – CDF comparison plot for one level result
    plot_level_sweep_diagnostics – full diagnostic figure (CDF + sweep trace)
"""
from __future__ import annotations

from dataclasses import dataclass, field
import warnings

import anytree
from anytree import PreOrderIter
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import alphaquant.cluster.cluster_utils as aqcluster_utils
import alphaquant.config.variables as aqvariables
import alphaquant.config.config as aqconfig
import logging

aqconfig.setup_logging()
LOGGER = logging.getLogger(__name__)


LEVEL_PAIRS = (
    ("gene", "seq"),
    ("seq", "mod_seq"),
    ("mod_seq", "mod_seq_charge"),
    ("mod_seq_charge", "ion_type"),
    ("frgion", "base"),
    ("ms1_isotopes", "base"),
)

# 1.0 down to -1.0 in steps of 0.1. The negative part is only reached when no cutoff
# meets the tolerance, in which case the tightest one prunes down to min_keep.
DEFAULT_CUTOFF_GRID = tuple(round(1.0 - 0.1 * k, 2) for k in range(21))
DEFAULT_TOLERANCE = 0.08
DEFAULT_MIN_KEEP = 1


@dataclass
class ParentPrecompute:
    """Precomputed correlation structure for one parent node.

    Built once per parent by ``_build_parent``; the removal order and
    max-r trajectory are stored so that ``survivors_at`` can replay any
    cutoff in O(n) without recomputing correlations.

    Attributes
    ----------
    parent_node:      the tree node this precompute belongs to
    child_nodes:      ordered tuple of children whose residuals were used
    C:                (n × n) Pearson correlation matrix; diagonal is NaN
    remove_order:     greedy removal sequence (indices into child_nodes)
    max_r_trajectory: max pairwise r after removing k children (length n)
    overlap:          (n × n) shared sample counts (pairwise mode only)
    """

    parent_node: anytree.Node
    child_nodes: tuple[anytree.Node, ...]
    C: np.ndarray
    remove_order: np.ndarray
    max_r_trajectory: np.ndarray
    overlap: np.ndarray | None = None

    def survivors_at(self, cutoff: float, min_keep: int) -> np.ndarray:
        """Return a boolean mask of children that survive at ``cutoff``.

        Replays the greedy removal order until ``max_r_trajectory`` drops
        below ``cutoff``, always retaining at least ``min_keep`` children.
        """
        n = self.C.shape[0]
        if n == 0:
            return np.zeros(0, dtype=bool)
        # at most n-min_keep children may be removed
        k_max = max(0, n - min_keep)
        # scan the trajectory: stop at the first step where max_r is already below cutoff
        k = 0
        while k <= k_max and self.max_r_trajectory[k] > cutoff:
            k += 1
        # clamp in case the loop overshot (shouldn't happen with monotone trajectory)
        if k > k_max:
            k = k_max
        # replay: mark the first k entries of the greedy removal order as dead
        alive = np.ones(n, dtype=bool)
        if k > 0:
            alive[self.remove_order[:k]] = False
        return alive


@dataclass
class LevelSweepResult:
    """Outcome of a full cutoff sweep for one (parent_level, child_level) pair.

    Attributes
    ----------
    level:             (parent_level, child_level) string pair
    cutoff:            chosen correlation cutoff
    d_before/d_after:  excess CDF distance before and after pruning
    n_parents:         total parents examined at this level
    parents_touched:   parents where at least one child was dropped
    children_dropped:  total children marked for exclusion
    grid_trace:        list of (cutoff, distance, dropped, touched) per grid step
    unmodified_sorted: sorted pairwise r values before pruning (for plotting)
    corrected_sorted:  sorted pairwise r values after pruning (for plotting)
    null_sorted:       sorted null distribution r values (for plotting)
    """

    level: tuple[str, str]
    cutoff: float
    d_before: float
    d_after: float
    n_parents: int
    parents_touched: int
    children_dropped: int
    grid_trace: list[tuple[float, float, int, int]] = field(default_factory=list)
    unmodified_sorted: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.float64))
    corrected_sorted: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.float64))
    null_sorted: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.float64))


def _node_matches_level(node, level: str) -> bool:
    if level == "ion_type":
        return node.type in {"frgion", "ms1_isotopes", "precursor"}
    return node.type == level


def _pairwise_corr(mat, min_overlap):
    """Return pairwise-complete Pearson correlations and overlap counts of the rows of mat."""
    X = np.asarray(mat, dtype=np.float64)
    V = np.isfinite(X).astype(np.float64)
    X0 = np.where(V > 0, X, 0.0)
    N = V @ V.T
    S = X0 @ V.T
    Q = (X0 * X0) @ V.T
    P = X0 @ X0.T
    with np.errstate(divide="ignore", invalid="ignore"):
        cov = P - S * S.T / N
        var_i = Q - S * S / N
        var_j = var_i.T
        C = cov / np.sqrt(var_i * var_j)
    const = (var_i <= 1e-10 * Q) | (var_j <= 1e-10 * Q.T)
    C = np.where(const, 0.0, C)
    C = np.clip(C, -1.0, 1.0)
    C[N < min_overlap] = np.nan
    np.fill_diagonal(C, np.nan)
    return C, N.astype(np.int64)


def _build_parent(parent_node, child_nodes, mat, min_overlap=None):
    """Build a ParentPrecompute by greedily computing the removal order.

    At each step the child with the highest mean pairwise correlation to the
    remaining set is removed.  The maximum pairwise r after each removal is
    recorded in ``max_r_trajectory`` and monotonically enforced (non-increasing)
    so that ``survivors_at`` can use a simple threshold scan.
    """
    if mat.shape[0] < 2:
        return None

    overlap = None
    if min_overlap is not None and np.isnan(mat).any():
        C, overlap = _pairwise_corr(mat, min_overlap)
    else:
        # compute full Pearson correlation matrix across children's residual vectors
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", r"invalid value encountered")
            C = np.corrcoef(mat)
        # constant rows produce NaN correlations; replace with 0 so they don't distort means
        if not np.all(np.isfinite(C)):
            C = np.nan_to_num(C, nan=0.0, posinf=1.0, neginf=-1.0)
        if min_overlap is not None:
            overlap = np.full(C.shape, mat.shape[1], dtype=np.int64)
    C = C.copy()
    # NaN on diagonal so nanmean excludes self-correlation when averaging rows
    np.fill_diagonal(C, np.nan)

    n = C.shape[0]
    alive = np.ones(n, dtype=bool)
    remove_order = []
    max_r = []

    # record the max pairwise r before any removal (step 0 of the trajectory)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", r"All-NaN slice encountered")
        init_max = float(np.nanmax(C)) if n >= 2 else -np.inf
    if not np.isfinite(init_max):
        init_max = -np.inf
    max_r.append(init_max)

    while alive.sum() > 1:
        # extract the submatrix of currently surviving children
        sub_idx = np.where(alive)[0]
        cc = C[np.ix_(sub_idx, sub_idx)]
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", r"Mean of empty slice")
            warnings.filterwarnings("ignore", r"All-NaN slice encountered")
            mean_r = np.nanmean(cc, axis=1)
        # the "worst" child is the one most correlated on average with its siblings;
        # replace NaN with -inf so it is never chosen as worst (avoids argmax crash)
        worst_local = int(np.nanargmax(np.where(np.isnan(mean_r), -np.inf, mean_r)))
        alive[sub_idx[worst_local]] = False
        remove_order.append(sub_idx[worst_local])
        # record the new maximum pairwise r among survivors after this removal
        if alive.sum() >= 2:
            rem = np.where(alive)[0]
            cc2 = C[np.ix_(rem, rem)]
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", r"All-NaN slice encountered")
                m = float(np.nanmax(cc2))
            if not np.isfinite(m):
                m = -np.inf
        else:
            m = -np.inf
        max_r.append(m)

    traj = np.asarray(max_r, dtype=np.float64)
    # enforce monotone non-increasing: numerical noise can cause slight upward bumps
    # which would break the threshold scan in survivors_at
    for i in range(1, traj.size):
        if traj[i] > traj[i - 1]:
            traj[i] = traj[i - 1]

    return ParentPrecompute(
        parent_node=parent_node,
        child_nodes=tuple(child_nodes),
        C=C.astype(np.float64),
        remove_order=np.asarray(remove_order, dtype=np.int64),
        max_r_trajectory=traj,
        overlap=overlap,
    )


def _pair_rs_from_C(C: np.ndarray, survivors: np.ndarray) -> np.ndarray:
    if survivors.sum() < 2:
        return np.empty(0, dtype=np.float64)
    idx = np.where(survivors)[0]
    sub = C[np.ix_(idx, idx)]
    # k=1 skips the diagonal, giving only unique off-diagonal pairs
    iu = np.triu_indices(sub.shape[0], k=1)
    vals = sub[iu]
    # drop NaN entries that arise from originally constant residual vectors
    vals = vals[~np.isnan(vals)]
    return vals.astype(np.float64, copy=False)


def _cross_parent_shuffle_null(mats: list[np.ndarray], rng: np.random.Generator) -> np.ndarray:
    """Build a null correlation distribution by shuffling rows across parents.

    All residual rows from every parent are pooled, randomly permuted, then
    re-assigned to groups of the original sizes.  Pairwise correlations within
    each group are computed and concatenated.  This destroys within-parent
    structure while preserving group sizes, giving the expected correlation
    distribution under the null hypothesis that children are unrelated.
    """
    if not mats:
        return np.empty(0, dtype=np.float64)
    # remember original group sizes so shuffled rows can be re-partitioned identically
    sizes = [m.shape[0] for m in mats]
    # pool all residual rows from all parents into one matrix and shuffle
    pool = np.vstack(mats)
    pool = pool[rng.permutation(pool.shape[0])]
    out = []
    idx = 0
    for size in sizes:
        # re-assign the next 'size' shuffled rows to this group
        chunk = pool[idx:idx + size]
        idx += size
        if size < 2:
            continue
        # skip constant rows: they produce NaN correlations and add no information
        keep = chunk.std(axis=1) > 0
        if keep.sum() < 2:
            continue
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", r"invalid value encountered")
            c = np.corrcoef(chunk[keep])
        iu = np.triu_indices(c.shape[0], k=1)
        vals = c[iu]
        vals = vals[~np.isnan(vals)]
        if vals.size:
            out.append(vals)
    if not out:
        return np.empty(0, dtype=np.float64)
    return np.concatenate(out).astype(np.float64, copy=False)


def _cross_parent_shuffle_null_pairwise(mats: list[np.ndarray], rng: np.random.Generator,
                                        min_overlap: int) -> tuple[np.ndarray, np.ndarray]:
    """Return null r values and overlap counts of a cross-parent shuffle with missing values."""
    if not mats:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.int64)
    sizes = [m.shape[0] for m in mats]
    pool = np.vstack(mats)
    pool = pool[rng.permutation(pool.shape[0])]
    rs, ns = [], []
    idx = 0
    for size in sizes:
        chunk = pool[idx:idx + size]
        idx += size
        if size < 2:
            continue
        C, N = _pairwise_corr(chunk, min_overlap)
        iu = np.triu_indices(size, k=1)
        r, n = C[iu], N[iu]
        ok = np.isfinite(r)
        if ok.any():
            rs.append(r[ok])
            ns.append(n[ok])
    if not rs:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.int64)
    return np.concatenate(rs).astype(np.float64), np.concatenate(ns).astype(np.int64)


def _null_mean_by_overlap(null_r: np.ndarray, null_n: np.ndarray, min_pairs: int = 20):
    """Return a function mapping overlap counts to the null mean r at that overlap."""
    overall = float(np.mean(null_r)) if null_r.size else 0.0
    keys, means = [], []
    for n in np.unique(null_n):
        sel = null_n == n
        if sel.sum() >= min_pairs:
            keys.append(int(n))
            means.append(float(np.mean(null_r[sel])))
    keys = np.asarray(keys, dtype=np.int64)
    means = np.asarray(means, dtype=np.float64)

    def null_mean_of(overlap):
        overlap = np.asarray(overlap)
        if keys.size == 0:
            return np.full(overlap.shape, overall, dtype=np.float64)
        nearest = np.abs(overlap[..., None] - keys).argmin(axis=-1)
        return means[nearest]

    return null_mean_of


def _sibling_overlaps(parents: list[ParentPrecompute]) -> np.ndarray:
    """Overlap counts of all known sibling pairs before pruning."""
    out = []
    for pp in parents:
        if pp.overlap is None:
            continue
        iu = np.triu_indices(pp.C.shape[0], k=1)
        ok = np.isfinite(pp.C[iu])
        out.append(pp.overlap[iu][ok])
    if not out:
        return np.empty(0, dtype=np.int64)
    return np.concatenate(out)


def _null_weights_matching_overlap(null_n: np.ndarray, sib_n: np.ndarray):
    """Return weights giving the null pairs the overlap distribution of the sibling pairs."""
    if null_n.size == 0 or sib_n.size == 0:
        return None
    null_vals, null_counts = np.unique(null_n, return_counts=True)
    sib_vals, sib_counts = np.unique(sib_n, return_counts=True)
    p_sib = dict(zip(sib_vals.tolist(), (sib_counts / sib_counts.sum()).tolist()))
    p_null = null_counts / null_counts.sum()
    ratio = np.array([p_sib.get(int(v), 0.0) / p for v, p in zip(null_vals, p_null)])
    w = ratio[np.searchsorted(null_vals, null_n)]
    if not np.any(w > 0):
        return None
    return w


def _aggregate_pair_rs(parents: list[ParentPrecompute], cutoff: float, min_keep: int) -> np.ndarray:
    chunks = []
    for pp in parents:
        alive = pp.survivors_at(cutoff, min_keep)
        if alive.sum() < 2:
            continue
        chunks.append(_pair_rs_from_C(pp.C, alive))
    if not chunks:
        return np.empty(0, dtype=np.float64)
    return np.concatenate(chunks)


def _excess_cdf_distance(corrected: np.ndarray, null_sorted: np.ndarray,
                         null_weights: np.ndarray | None = None) -> float:
    """One-sided excess CDF distance between corrected and null distributions.

    Returns max over r of ``F_null(r) − F_corrected(r)``, clipped to 0 from
    below.  A value of 0 means the corrected distribution is nowhere above the
    null; higher values indicate residual excess correlation. ``null_weights``
    gives a weighted null CDF.
    """
    if corrected.size == 0 or null_sorted.size == 0:
        return 0.0
    corr_sorted = np.sort(corrected)
    # evaluate both CDFs on the union of all observed r values
    grid = np.unique(np.concatenate([corr_sorted, null_sorted]))
    # searchsorted with side="right" gives F(r) = P(X ≤ r) at each grid point
    f_corr = np.searchsorted(corr_sorted, grid, side="right") / corr_sorted.size
    if null_weights is None:
        f_null = np.searchsorted(null_sorted, grid, side="right") / null_sorted.size
    else:
        cum_w = np.concatenate([[0.0], np.cumsum(null_weights)])
        f_null = cum_w[np.searchsorted(null_sorted, grid, side="right")] / cum_w[-1]
    # one-sided: only penalise when the corrected distribution exceeds the null
    # (F_null > F_corr means more mass above r in corrected than null → excess correlation)
    return float(np.max(np.maximum(f_null - f_corr, 0.0)))


def run_level_sweep(
    parents: list[ParentPrecompute],
    null_sorted: np.ndarray,
    *,
    cutoff_grid: tuple[float, ...] = DEFAULT_CUTOFF_GRID,
    tolerance: float = DEFAULT_TOLERANCE,
    min_keep: int = DEFAULT_MIN_KEEP,
    level: tuple[str, str] = ("", ""),
    null_weights: np.ndarray | None = None,
):
    """Sweep correlation cutoffs and return the mildest one within tolerance.

    For each cutoff in ``cutoff_grid`` (scanned from loose to tight), the
    surviving pairwise r values are collected and the excess CDF distance to
    the null is computed.  The first cutoff whose distance falls at or below
    ``tolerance`` is chosen.  If none qualifies the tightest cutoff is used
    unconditionally.

    Parameters
    ----------
    parents:     precomputed parent structures for this level pair
    null_sorted: sorted null pairwise r values (from cross-parent shuffle)
    cutoff_grid: correlation thresholds to scan, ordered loose → tight
    tolerance:   maximum allowed excess CDF distance D after pruning
    min_keep:    minimum children to retain per parent regardless of cutoff
    level:       (parent_level, child_level) label stored in the result
    null_weights: optional weights aligned with ``null_sorted``

    Returns
    -------
    LevelSweepResult with the chosen cutoff and full diagnostic traces.
    """
    # measure baseline excess distance with no pruning (cutoff = 1.0 keeps everyone)
    baseline = _aggregate_pair_rs(parents, 1.0, min_keep)
    d_before = _excess_cdf_distance(baseline, null_sorted, null_weights)

    chosen = None
    trace = []
    for cutoff in cutoff_grid:
        touched = 0
        dropped = 0
        chunks = []
        for pp in parents:
            alive = pp.survivors_at(cutoff, min_keep)
            n_drop = int(pp.C.shape[0] - alive.sum())
            if n_drop > 0:
                touched += 1
                dropped += n_drop
            if alive.sum() >= 2:
                chunks.append(_pair_rs_from_C(pp.C, alive))
        corrected = np.concatenate(chunks) if chunks else np.empty(0, dtype=np.float64)
        d = _excess_cdf_distance(corrected, null_sorted, null_weights)
        trace.append((cutoff, d, dropped, touched))
        # take the first (loosest) cutoff that already satisfies the tolerance —
        # prefer dropping as few children as possible
        if chosen is None and d <= tolerance:
            chosen = (cutoff, d, corrected, dropped, touched)

    # if no cutoff reached tolerance, fall back to the tightest one in the grid
    if chosen is None:
        cutoff, d, dropped, touched = trace[-1]
        corrected = _aggregate_pair_rs(parents, cutoff, min_keep)
        chosen = (cutoff, d, corrected, dropped, touched)

    cutoff, d_after, corrected, dropped, touched = chosen
    return LevelSweepResult(
        level=level,
        cutoff=float(cutoff),
        d_before=float(d_before),
        d_after=float(d_after),
        n_parents=len(parents),
        parents_touched=int(touched),
        children_dropped=int(dropped),
        grid_trace=trace,
        unmodified_sorted=np.sort(baseline),
        corrected_sorted=np.sort(corrected),
        null_sorted=np.asarray(null_sorted, dtype=np.float64),
    )


def _corr_budget_cols(c1_cols, c2_cols):
    """Columns to keep for the sibling-correlation estimate, per RESIDUAL_DECORR_CORR_MODE.
    Returns None (use all) for mode 'off'. For mode 'cap', picks up to RESIDUAL_DECORR_CORR_CAP
    columns from EACH condition, deterministically evenly spaced, keeping both conditions
    represented -- so the correlation is never estimated more precisely than ~2*CAP samples."""
    mode = aqvariables.RESIDUAL_DECORR_CORR_MODE
    na, nb = len(c1_cols), len(c2_cols)
    if mode == "cap":
        cap = aqvariables.RESIDUAL_DECORR_CORR_CAP
        ka, kb = min(na, cap), min(nb, cap)
    else:
        return None
    def pick(cols, k):
        k = max(1, min(int(k), len(cols)))
        idx = sorted(set(np.linspace(0, len(cols) - 1, k).round().astype(int).tolist()))
        return [cols[i] for i in idx]
    return pick(list(c1_cols), ka) + pick(list(c2_cols), kb)


def attach_lm_residuals(protnodes, df_c1_normed, df_c2_normed, min_n_per_cond=2):
    """Attach per-ion residuals from ``log2(intensity) ~ condition``.

    The AlphaQuant pipeline passes log2-normalized intensities here.  The
    saved ``*.normed.tsv`` tables are exponentiated for output, so callers that
    start from those files must convert them back to log2 before using this
    helper.
    """
    # build a single intensity matrix with all samples from both conditions
    X = pd.concat([df_c1_normed, df_c2_normed], axis=1)
    c1_cols = list(df_c1_normed.columns)
    c2_cols = list(df_c2_normed.columns)
    X = X.astype(float)

    # compute within-condition means per ion (row-wise)
    m1 = X[c1_cols].mean(axis=1, skipna=True)
    m2 = X[c2_cols].mean(axis=1, skipna=True)

    # subtract the within-condition mean: residual = intensity - condition mean
    # this removes the fold-change signal, leaving only condition-independent noise
    res = X.copy()
    res[c1_cols] = X[c1_cols].sub(m1, axis=0)
    res[c2_cols] = X[c2_cols].sub(m2, axis=0)
    # mask ions with too few valid values in either condition — their residuals are unreliable
    n1_ok = X[c1_cols].notna().sum(axis=1) >= int(min_n_per_cond)
    n2_ok = X[c2_cols].notna().sum(axis=1) >= int(min_n_per_cond)
    res.loc[~(n1_ok & n2_ok), :] = np.nan

    # optional correlation-estimation budget: cap the columns used for the sibling-correlation
    # so its precision (hence pruning aggressiveness) does not blow up at high sample count.
    keep = _corr_budget_cols(c1_cols, c2_cols)
    if keep is not None:
        res = res[keep]

    for protnode in protnodes:
        # initialise residuals to None on every node before filling
        for node in PreOrderIter(protnode):
            node.residuals = None

        # assign residual vectors to base (leaf) ions by matching ion name to the matrix index
        for node in PreOrderIter(protnode):
            if node.type != "base":
                continue
            if node.name in res.index:
                node.residuals = res.loc[node.name].to_numpy(dtype=float)
            else:
                node.residuals = None

        # propagate residuals bottom-up: each non-base node gets the column-wise mean
        # of its children's residual vectors, so higher-level nodes carry an averaged
        # representation of shared technical variation across their subtree
        for level_nodes in aqcluster_utils.iterate_through_tree_levels_bottom_to_top(protnode):
            for node in level_nodes:
                if node.type == "base":
                    continue
                vecs = [
                    child.residuals
                    for child in node.children
                    if isinstance(getattr(child, "residuals", None), np.ndarray)
                ]
                if not vecs:
                    node.residuals = None
                    continue
                stacked = np.vstack(vecs)
                with warnings.catch_warnings():
                    warnings.filterwarnings("ignore", message="Mean of empty slice")
                    with np.errstate(all="ignore"):
                        mean_vec = np.nanmean(stacked, axis=0)
                # if all samples are NaN after averaging, treat as missing
                node.residuals = None if np.all(np.isnan(mean_vec)) else mean_vec


def _collect_level_parents(protnodes, parent_level, child_level, min_overlap=None):
    """Return the parents of one level pair with the children usable for correlations."""
    parents = []
    for protnode in protnodes:
        for node in PreOrderIter(protnode):
            if not _node_matches_level(node, parent_level):
                continue
            child_nodes = []
            vecs = []
            for child in node.children:
                if not _node_matches_level(child, child_level):
                    continue
                v = getattr(child, "residuals", None)
                if v is None or not isinstance(v, np.ndarray):
                    continue
                if min_overlap is None:
                    # skip children with any NaN sample —
                    # NaN entries would propagate into the correlation matrix
                    if np.any(np.isnan(v)):
                        continue
                elif int(np.isfinite(v).sum()) < min_overlap:
                    continue
                child_nodes.append(child)
                vecs.append(v)
            # need at least 2 children to form a correlation matrix
            if len(vecs) < 2:
                continue
            mat = np.vstack(vecs)
            pp = _build_parent(node, child_nodes, mat, min_overlap=min_overlap)
            if pp is not None:
                parents.append(pp)
    return parents


def _residual_n_cols(protnodes):
    """Return the number of samples in the residual vectors."""
    for protnode in protnodes:
        for node in PreOrderIter(protnode):
            v = getattr(node, "residuals", None)
            if isinstance(v, np.ndarray):
                return int(v.size)
    return 0


def _n_valid(node):
    v = getattr(node, "residuals", None)
    return int(np.isfinite(v).sum()) if isinstance(v, np.ndarray) else 0


def _level_children_have_missing(protnodes, parent_level, child_level):
    """Return True if any child at this level has a missing residual value."""
    for protnode in protnodes:
        for node in PreOrderIter(protnode):
            if not _node_matches_level(node, parent_level):
                continue
            for child in node.children:
                if not _node_matches_level(child, child_level):
                    continue
                v = getattr(child, "residuals", None)
                if isinstance(v, np.ndarray) and np.isnan(v).any():
                    return True
    return False


def _assign_pairwise_deff(protnodes, parents, cutoff, min_keep, null_mean_of, smalln,
                          parent_level="gene", child_level="seq"):
    """Set the survivor and raw design-effect correlations of every parent at this level."""
    for protnode in protnodes:
        for node in PreOrderIter(protnode):
            if not _node_matches_level(node, parent_level):
                continue
            for child in node.children:
                if _node_matches_level(child, child_level):
                    child.residual_well_measured = _n_valid(child) > smalln

    raw_means, surv_means = [], []
    for pp in parents:
        n = pp.C.shape[0]
        overlap = pp.overlap if pp.overlap is not None else np.full((n, n), _n_valid(pp.child_nodes[0]))
        excess = pp.C - null_mean_of(overlap)
        iu = np.triu_indices(n, k=1)
        raw = excess[iu]
        raw = raw[np.isfinite(raw)]
        if raw.size:
            raw_means.append(float(np.mean(raw)))
        sel = pp.survivors_at(cutoff, min_keep) & np.array(
            [bool(getattr(c, "residual_well_measured", False)) for c in pp.child_nodes])
        if sel.sum() >= 2:
            sub = excess[np.ix_(sel, sel)]
            surv = sub[np.triu_indices(sub.shape[0], k=1)]
            surv = surv[np.isfinite(surv)]
            if surv.size:
                surv_means.append(float(np.mean(surv)))
    rho_raw = max(0.0, float(np.mean(raw_means))) if raw_means else 0.0
    rho_surv = max(0.0, float(np.mean(surv_means))) if surv_means else rho_raw

    for protnode in protnodes:
        for node in PreOrderIter(protnode):
            if _node_matches_level(node, parent_level):
                node.icc_rho_survivor = rho_surv
                node.icc_rho_raw = rho_raw
    msg = (f"deff {parent_level}->{child_level} (pairwise missing values): survivor rho={rho_surv:.4f} "
           f"(parents={len(surv_means)})  raw rho={rho_raw:.4f} (parents={len(raw_means)})")
    LOGGER.info(msg)
    print(msg, flush=True)
    return rho_surv, rho_raw


_N_LCA_CLASSES = 5


def _leaf_weights(node, only_use_mainclust=True):
    """Return the linear weight of every base ion in the aggregated z-value of node."""
    if node.type == "base":
        return {node: 1.0}
    childs = [x for x in node.children
              if x.is_included and (not only_use_mainclust or x.cluster == 0)
              and not aqcluster_utils.node_is_excluded_from_aggregation(x)]
    childs = aqcluster_utils.get_selected_nodes_for_zvalcalc(childs, False, node) if childs else []
    if not childs:
        childs = [x for x in node.children if x.is_included]
        if not childs:
            return {}
    n = len(childs)
    if n == 1:
        all_eligible = [x for x in node.children
                        if x.is_included and (not only_use_mainclust or x.cluster == 0)]
        if getattr(aqvariables, "MEDIAN_ON_COLLAPSE", False) and len(all_eligible) > 1:
            childs, a = all_eligible, 1.0 / len(all_eligible)
        else:
            a = 1.0
    else:
        rho = aqcluster_utils.effective_icc(node, childs)
        a = 1.0 / np.sqrt(n * (1.0 + (n - 1) * rho))
    out = {}
    for child in childs:
        for leaf, w in _leaf_weights(child, only_use_mainclust).items():
            out[leaf] = out.get(leaf, 0.0) + a * w
    return out


def _protein_class_stats(protnode):
    """Return weights and residual correlations of one protein per relationship class."""
    weights = _leaf_weights(protnode)
    leaves = [n for n in PreOrderIter(protnode)
              if n.type == "base" and isinstance(getattr(n, "residuals", None), np.ndarray)]
    if len(leaves) < 2:
        return None
    R = np.vstack([l.residuals for l in leaves])
    R = np.where(np.isfinite(R), R, np.nan)
    if aqvariables.RESIDUAL_MISSING_VALUES == "pairwise" and np.isnan(R).any():
        Rc = R - np.nanmean(R, axis=1, keepdims=True)
        ok = np.nansum(Rc ** 2, axis=1) > 0
        if ok.sum() < 2:
            return None
        leaves = [l for l, k in zip(leaves, ok) if k]
        min_overlap = max(2, min(aqvariables.RESIDUAL_PAIRWISE_MIN_OVERLAP, R.shape[1]))
        C, _ = _pairwise_corr(R[ok], min_overlap)
    else:
        R = R - np.nanmean(R, axis=1, keepdims=True)
        R = np.where(np.isfinite(R), R, 0.0)
        norms = np.sqrt((R ** 2).sum(axis=1))
        ok = norms > 0
        if ok.sum() < 2:
            return None
        leaves = [l for l, k in zip(leaves, ok) if k]
        Z = R[ok] / norms[ok, None]
        C = Z @ Z.T
    anc = np.asarray([[id(l.path[d]) if d < len(l.path) else id(l) for d in range(1, 5)]
                      for l in leaves])
    lca = np.zeros(C.shape, dtype=int)
    same = np.ones(C.shape, dtype=bool)
    for d in range(4):
        same &= anc[:, d][:, None] == anc[:, d][None, :]
        lca += same
    iu = np.triu_indices(len(leaves), 1)
    r_pairs, cls_pairs = C[iu], lca[iu]
    w = np.array([weights.get(l, 0.0) for l in leaves])
    ww = (w[:, None] * w[None, :])[iu]
    n_pep = len({l.path[1].name for l, wl in zip(leaves, w) if wl > 0 and len(l.path) > 1})
    known = np.isfinite(r_pairs)
    return dict(sumw2=float(np.sum(w ** 2)),
                sum_r=np.bincount(cls_pairs[known], weights=r_pairs[known], minlength=_N_LCA_CLASSES),
                n_pairs=np.bincount(cls_pairs[known], minlength=_N_LCA_CLASSES),
                wsum=2.0 * np.bincount(cls_pairs, weights=ww, minlength=_N_LCA_CLASSES),
                n_pep=n_pep)


def _two_group_fit(x, n_iter=200):
    """Fit a one-dimensional two-component Gaussian mixture by EM."""
    x = np.asarray(x, dtype=float)
    n = x.size

    def npdf(v, m, s):
        return np.exp(-0.5 * ((v - m) / s) ** 2) / (s * np.sqrt(2 * np.pi))

    sd1 = max(float(x.std()), 1e-6)
    ll1 = float(np.sum(np.log(npdf(x, x.mean(), sd1) + 1e-300)))
    mu = np.quantile(x, [0.25, 0.95])
    sd = np.array([sd1, sd1])
    w = np.array([0.8, 0.2])
    for _ in range(n_iter):
        d = np.vstack([w[k] * npdf(x, mu[k], sd[k]) for k in range(2)]) + 1e-300
        resp = d / d.sum(axis=0)
        nk = resp.sum(axis=1)
        w = nk / n
        mu = (resp @ x) / nk
        sd = np.sqrt(np.maximum((resp * (x[None, :] - mu[:, None]) ** 2).sum(axis=1) / nk, 1e-8))
    ll2 = float(np.sum(np.log(d.sum(axis=0))))
    hi = int(np.argmax(mu))
    lo = 1 - hi
    dbic = (-2 * ll1 + 2 * np.log(n)) - (-2 * ll2 + 5 * np.log(n))
    return dict(mu_low=float(mu[lo]), sd_low=float(sd[lo]), mu_high=float(mu[hi]),
                sd_high=float(sd[hi]), w_high=float(w[hi]), dBIC=float(dbic), p_high=resp[hi])


def _protein_prior_df(protnodes):
    """Return the residual and prior degrees of freedom of the protein-level variances."""
    from scipy.special import digamma, polygamma
    s2, ds = [], []
    for protnode in protnodes:
        r = getattr(protnode, "residuals", None)
        if r is None:
            continue
        r = np.asarray(r, dtype=float)
        n_ok = int(np.isfinite(r).sum())
        if n_ok < 3:
            continue
        v = float(np.nansum(r ** 2)) / (n_ok - 2)
        if v > 0:
            s2.append(v)
            ds.append(n_ok - 2)
    if len(s2) < 10:
        return 0, np.inf
    d = int(np.median(ds))
    e = np.log(np.array(s2)) - digamma(d / 2.0) + np.log(d / 2.0)
    evar = float(np.var(e, ddof=1) - polygamma(1, d / 2.0))
    if evar <= 0:
        return d, np.inf
    y = 0.5 + 1.0 / evar
    for _ in range(50):
        tri = polygamma(1, y)
        dif = tri * (1.0 - tri / evar) / polygamma(2, y)
        y += dif
        if abs(dif / y) < 1e-10:
            break
    return d, float(2.0 * y)


def apply_protein_adjustments(protnodes):
    """Set the few-peptide variance factor and t reference of each protein."""
    fewpep = aqvariables.RESIDUAL_FEWPEP_CORRECTION
    mixture = aqvariables.RESIDUAL_MIXTURE_CORRECTION
    tref = aqvariables.RESIDUAL_T_REFERENCE
    stats, nodes = [], []
    for protnode in protnodes:
        protnode.protein_vif = 1.0
        protnode.protein_tail = None
        s = _protein_class_stats(protnode)
        if s is not None:
            stats.append(s)
            nodes.append(protnode)
    if len(stats) < 10:
        LOGGER.info("protein adjustments: only %d estimable proteins, skipped", len(stats))
        return
    mu_class = np.zeros(_N_LCA_CLASSES)
    class_present = np.zeros(_N_LCA_CLASSES, dtype=bool)
    for c in range(_N_LCA_CLASSES):
        r = [s["sum_r"][c] / s["n_pairs"][c] for s in stats if s["n_pairs"][c] > 0]
        if len(r) >= 10:
            mu_class[c] = max(0.0, float(np.mean(r)))
            class_present[c] = True
    vifs = np.ones(len(stats))
    info = []
    if fewpep:
        zb = np.array([n.z_val for p in protnodes for n in PreOrderIter(p)
                       if n.type == "base" and np.isfinite(getattr(n, "z_val", np.nan))])
        kappa = float(np.median(zb ** 2) / 0.45494) if zb.size else 1.0
        within = [mu_class[c] for c in (1, 2, 3) if class_present[c]]
        rho_pw = min(within) if within else 0.0
        rho_fp = np.array([mu_class[0], rho_pw, rho_pw, rho_pw, rho_pw])
        maxpep = aqvariables.RESIDUAL_FEWPEP_MAXPEP
        f_fewpep = np.array([max(1.0, kappa * (s["sumw2"] + float(np.dot(s["wsum"], rho_fp))))
                             if s["n_pep"] <= maxpep else 1.0 for s in stats])
        vifs *= f_fewpep
        info.append(f"few-peptide: kappa={kappa:.3f} rho0={mu_class[0]:.3f} rho_pw={rho_pw:.3f} "
                    f"corrected={int((f_fewpep > 1).sum())}")
    if mixture:
        ok = np.array([s["n_pairs"][0] >= aqvariables.RESIDUAL_MIXTURE_MIN_PAIRS for s in stats])
        mix_on = False
        if ok.sum() >= aqvariables.RESIDUAL_MIXTURE_MIN_PROTEINS:
            c_p = np.array([s["sum_r"][0] / s["n_pairs"][0] for s, k in zip(stats, ok) if k])
            mix = _two_group_fit(c_p)
            mix_on = (mix["dBIC"] > aqvariables.RESIDUAL_MIXTURE_MIN_DBIC
                      and mix["mu_high"] >= aqvariables.RESIDUAL_MIXTURE_HIGH_MIN
                      and mix["w_high"] >= aqvariables.RESIDUAL_MIXTURE_WEIGHT_MIN
                      and mix["mu_high"] - mix["mu_low"]
                      > aqvariables.RESIDUAL_MIXTURE_SEPARATION * mix["sd_low"])
            info.append(f"mixture: on={mix_on} mu_low={mix['mu_low']:.3f} mu_high={mix['mu_high']:.3f} "
                        f"w_high={mix['w_high']:.3f} dBIC={mix['dBIC']:.0f}")
        else:
            info.append(f"mixture: off (only {int(ok.sum())} proteins with a c_p)")
        if mix_on:
            p_high = np.zeros(len(stats))
            p_high[ok] = mix["p_high"]
            rho_grp = np.clip(p_high * mix["mu_high"] + (1 - p_high) * mix["mu_low"], 0.0, 0.99)
            rho_mix = np.tile(mu_class, (len(stats), 1))
            for c in range(_N_LCA_CLASSES):
                if c == 0 or class_present[c]:
                    rho_mix[:, c] = np.maximum(rho_mix[:, c], rho_grp)
            num = np.array([s["sumw2"] + float(np.dot(s["wsum"], rho_mix[i])) for i, s in enumerate(stats)])
            ref = np.array([s["sumw2"] + float(np.dot(s["wsum"], mu_class)) for s in stats])
            m_p = np.maximum(num / np.where(ref > 0, ref, 1.0), 1.0)
            vifs *= m_p
            info.append(f"mixture corrected={int((m_p > 1).sum())}")
    if tref:
        d_res, d0 = _protein_prior_df(nodes)
        smalln = aqvariables.RESIDUAL_DEFF_SMALLN_TOTAL
        tail_on = bool(smalln) and d_res > 0 and d_res + 2 <= smalln
        if tail_on:
            for protnode, s in zip(nodes, stats):
                share = min(max(1.0 - float(s["sumw2"]), 0.0), 1.0)
                if share > 1e-6:
                    protnode.protein_tail = ("ts", (d_res + d0) / share ** 2)
        info.append(f"t reference: on={tail_on} d={d_res} d0={d0:.2f}")
    for protnode, v in zip(nodes, vifs):
        protnode.protein_vif = float(v)
    msg = "protein adjustments: " + "  ".join(info)
    LOGGER.info(msg)
    print(msg, flush=True)


def apply_residual_decorrelation(
    protnodes,
    df_c1_normed,
    df_c2_normed,
    *,
    tolerance=DEFAULT_TOLERANCE,
    min_keep=DEFAULT_MIN_KEEP,
    cutoff_grid=DEFAULT_CUTOFF_GRID,
    aggregation_mode="stouffer_decorrelation",
    null_seed=42,
    plot_dir=None,
):
    """Main entry point: run full residual decorrelation on a list of protein nodes.

    Steps
    -----
    1. Attach within-condition mean residuals to every node (``attach_lm_residuals``).
    2. For each level pair in ``LEVEL_PAIRS``, build a cross-parent shuffle null,
       run the cutoff sweep, and mark pruned children with
       ``node.exclude_residual_decorrelation = True``.
    3. Optionally apply PTM fragment selection if ``PTM_FRAGMENT_SELECTION`` is set.
    4. Re-aggregate all node statistics bottom-up using ``aggregation_mode``.
    5. Strip residual arrays from nodes to keep the tree serializable.

    Parameters
    ----------
    protnodes:        list of root protein nodes (anytree)
    df_c1_normed:     log2-normalized intensities for condition 1 (ions × samples)
    df_c2_normed:     log2-normalized intensities for condition 2 (ions × samples)
    tolerance:        maximum excess CDF distance D allowed after pruning
    min_keep:         minimum children retained per parent at each level
    cutoff_grid:      correlation cutoffs to sweep per level pair
    aggregation_mode: z-aggregation mode used when re-aggregating after pruning
    null_seed:        random seed for the cross-parent shuffle null

    Returns
    -------
    pandas.DataFrame summarising cutoffs, distances, and drop counts per level.
    """
    # reset exclusion flags in case this function is called more than once on the same nodes
    for protnode in protnodes:
        for node in PreOrderIter(protnode):
            node.exclude_residual_decorrelation = False
            node.exclude_ptm_fragment_selection = False
            if aqvariables.RESIDUAL_DEFF_CORRECTION:
                node.icc_correction = 0.0
            for attr in ("icc_rho_survivor", "icc_rho_raw", "residual_well_measured"):
                if hasattr(node, attr):
                    delattr(node, attr)

    # step 1: compute within-condition residuals and attach them to every node
    attach_lm_residuals(protnodes, df_c1_normed, df_c2_normed)

    rng = np.random.default_rng(null_seed)
    level_results = []

    pairwise = aqvariables.RESIDUAL_MISSING_VALUES == "pairwise"
    min_overlap = None
    if pairwise:
        min_overlap = max(2, min(aqvariables.RESIDUAL_PAIRWISE_MIN_OVERLAP,
                                 _residual_n_cols(protnodes)))

    # step 2: run the sweep for each level pair independently
    for parent_level, child_level in LEVEL_PAIRS:
        parents = _collect_level_parents(protnodes, parent_level, child_level,
                                         min_overlap=min_overlap)
        # build the null from the same residual matrices used for the real sweep
        mats = [
            np.vstack([child.residuals for child in pp.child_nodes])
            for pp in parents
        ]
        matrices_missing = pairwise and any(np.isnan(m).any() for m in mats)
        null_weights = None
        if matrices_missing:
            null_r, null_n = _cross_parent_shuffle_null_pairwise(mats, rng, min_overlap)
            order = np.argsort(null_r, kind="stable")
            null_sorted, null_n = null_r[order], null_n[order]
            null_weights = _null_weights_matching_overlap(null_n, _sibling_overlaps(parents))
            null_mean_of = _null_mean_by_overlap(null_sorted, null_n)
        else:
            null_sorted = np.sort(_cross_parent_shuffle_null(mats, rng))
            _scalar_null_mean = float(np.mean(null_sorted)) if null_sorted.size else 0.0
            null_mean_of = (lambda overlap, m=_scalar_null_mean:
                            np.full(np.shape(overlap), m, dtype=np.float64))
        n_total = next((m.shape[1] for m in mats if getattr(m, "size", 0)), 0)
        sweep = run_level_sweep(
            parents,
            null_sorted,
            cutoff_grid=cutoff_grid,
            tolerance=tolerance,
            min_keep=min_keep,
            level=(parent_level, child_level),
            null_weights=null_weights,
        )
        level_results.append(sweep)
        msg = (
            f"residual decorrelation {parent_level}->{child_level}: "
            f"cutoff={sweep.cutoff:g} "
            f"D={sweep.d_before:.4g}->{sweep.d_after:.4g} "
            f"dropped={sweep.children_dropped:,} "
            f"parents_touched={sweep.parents_touched:,}/{sweep.n_parents:,}"
        )
        LOGGER.info(msg)
        print(msg, flush=True)

        # design effect on the residual correlation, recorded on the parent so that
        # aggregation applies deff=1+(n-1)*rho. Excess over the null mean rather than raw
        # rho: the null absorbs the finite-sample floor of short residual vectors.
        null_mean = float(np.mean(null_sorted)) if null_sorted.size else 0.0
        survivor_means = []
        parents_with_pairs = []
        # mark children that did not survive the chosen cutoff
        for pp in parents:
            survivors = pp.survivors_at(sweep.cutoff, min_keep)
            for keep, child in zip(survivors, pp.child_nodes):
                if not keep:
                    child.exclude_residual_decorrelation = True
            if aqvariables.RESIDUAL_DEFF_CORRECTION:
                resid_rs = _pair_rs_from_C(pp.C, survivors)
                if resid_rs.size:
                    survivor_means.append(float(np.mean(resid_rs)))
                    parents_with_pairs.append(pp)
                else:
                    pp.parent_node.icc_correction = 0.0
        # gene->seq only: that level carries the protein-level random effect shared across a
        # protein's peptides, which the ion-variance model does not capture. Gated on d_before
        # so that peptides no more correlated than the null stay a no-op.
        # independent of the pruning tolerance: sharing one value meant a loose tolerance
        # switched the correction off where it was still needed. None = old coupled behaviour.
        gate_tol = aqvariables.RESIDUAL_DEFF_GATE_TOLERANCE
        if gate_tol is None:
            gate_tol = tolerance
        gate_open = sweep.d_before > gate_tol
        # below this sample count the per-dataset correlation is unmeasurable, so survivor rho
        # reads ~0 while the correlation still leaks into the Stouffer sum: use raw rho instead.
        smalln = aqvariables.RESIDUAL_DEFF_SMALLN_TOTAL
        use_raw = bool(smalln) and n_total <= smalln
        pairwise_deff = (pairwise and parent_level == "gene"
                         and _level_children_have_missing(protnodes, parent_level, child_level))
        if aqvariables.RESIDUAL_DEFF_CORRECTION and parent_level == "gene":
            LOGGER.info("deff gate gene->seq: d_before=%.4f gate_tol=%.4f n_total=%d -> %s%s",
                        sweep.d_before, gate_tol, n_total,
                        "OPEN" if gate_open else "CLOSED (deff off)",
                        " [pairwise per-pair rho]" if pairwise_deff
                        else (" [raw small-n ICC]" if use_raw else ""))
        if aqvariables.RESIDUAL_DEFF_CORRECTION and parent_level == "gene" and gate_open and pairwise_deff:
            _assign_pairwise_deff(protnodes, parents, sweep.cutoff, min_keep, null_mean_of,
                                  smalln, parent_level, child_level)
        elif aqvariables.RESIDUAL_DEFF_CORRECTION and parent_level == "gene" and gate_open:
            if use_raw:
                # raw pooled ICC: mean pairwise correlation among ALL children (no pruning)
                source_means = []
                for pp in parents:
                    raw_rs = _pair_rs_from_C(pp.C, pp.survivors_at(1.0, min_keep))
                    if raw_rs.size:
                        source_means.append(float(np.mean(raw_rs)))
            else:
                source_means = survivor_means
            # clip once on the level mean, not per parent: per-parent means are noisy and
            # clipping each at zero would rectify that noise into a positive bias.
            level_excess = (max(0.0, float(np.mean(source_means)) - null_mean)
                            if source_means else 0.0)
            for pp in parents_with_pairs:
                pp.parent_node.icc_correction = level_excess
            LOGGER.info(
                "deff %s->%s: mean %s rho=%.4f  null mean=%.4f  "
                "LEVEL excess rho=%.4f (parents=%d)",
                parent_level, child_level, "RAW" if use_raw else "survivor",
                float(np.mean(source_means)) if source_means else 0.0,
                null_mean, level_excess, len(source_means),
            )

    # optional: save the per-level distribution diagnostics (before/after/null CDFs
    # + cutoff sweep trace) using AlphaQuant's own plotting.
    if plot_dir is not None:
        import os
        os.makedirs(plot_dir, exist_ok=True)
        for sweep in level_results:
            try:
                fig = plot_level_sweep_diagnostics(sweep)
                fig.savefig(os.path.join(plot_dir, f"decorr_{sweep.level[0]}__{sweep.level[1]}.png"),
                            dpi=120)
                plt.close(fig)
            except Exception as exc:
                LOGGER.warning("could not save decorrelation plot for %s: %s", sweep.level, exc)

    # step 3 (optional): apply PTM fragment selection on top of decorrelation exclusions
    if aqvariables.PTM_FRAGMENT_SELECTION:
        n_ptm_dropped, n_ptm_parents = aqcluster_utils.apply_ptm_fragment_selection(
            protnodes,
        )
        LOGGER.info(
            "PTM fragment low-|Z| selection after residual decorrelation: "
            "dropped %s children across %s frgion parents",
            n_ptm_dropped,
            n_ptm_parents,
        )
        print(
            "PTM fragment low-|Z| selection after residual decorrelation: "
            f"dropped {n_ptm_dropped:,} children across "
            f"{n_ptm_parents:,} frgion parents",
            flush=True,
        )

    # step 4: re-aggregate node statistics bottom-up now that exclusion flags are set
    for protnode in protnodes:
        for level_nodes in aqcluster_utils.iterate_through_tree_levels_bottom_to_top(protnode):
            for node in level_nodes:
                if node.type == "base":
                    continue
                aqcluster_utils.aggregate_node_properties(
                    node,
                    only_use_mainclust=True,
                    peptide_outlier_filtering=False,
                    aggregation_mode=aggregation_mode,
                )

    if (aqvariables.RESIDUAL_FEWPEP_CORRECTION or aqvariables.RESIDUAL_T_REFERENCE
            or aqvariables.RESIDUAL_MIXTURE_CORRECTION):
        apply_protein_adjustments(protnodes)
        for protnode in protnodes:
            aqcluster_utils.aggregate_node_properties(
                protnode,
                only_use_mainclust=True,
                peptide_outlier_filtering=False,
                aggregation_mode=aggregation_mode,
            )

    # step 5: residual vectors are only needed during the sweep; remove them before
    # downstream ML reordering / JSON export to keep the tree serializable
    for protnode in protnodes:
        for node in PreOrderIter(protnode):
            if hasattr(node, "residuals"):
                delattr(node, "residuals")

    summary = pd.DataFrame(
        [
            {
                "parent_level": result.level[0],
                "child_level": result.level[1],
                "cutoff": result.cutoff,
                "d_before": result.d_before,
                "d_after": result.d_after,
                "n_parents": result.n_parents,
                "parents_touched": result.parents_touched,
                "children_dropped": result.children_dropped,
            }
            for result in level_results
        ]
    )
    if not summary.empty:
        LOGGER.info("Residual decorrelation summary:\n%s", summary.to_string(index=False))
    return summary


def plot_level_sweep_cdfs(level_result: LevelSweepResult, *, ax=None, title: str | None = None):
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 4))

    for values, label, color in (
        (level_result.null_sorted, "null", "#7f8c8d"),
        (level_result.unmodified_sorted, "before", "#d35400"),
        (level_result.corrected_sorted, "after", "#1f77b4"),
    ):
        if values.size == 0:
            continue
        y = np.arange(1, values.size + 1) / values.size
        ax.step(values, y, where="post", label=label, color=color)

    ax.set_xlabel("pairwise residual correlation r")
    ax.set_ylabel("cumulative fraction")
    if title is None:
        title = (
            f"{level_result.level[0]} -> {level_result.level[1]} | "
            f"cutoff={level_result.cutoff:.2f}, D={level_result.d_after:.3f}"
        )
    ax.set_title(title)
    ax.legend()
    ax.grid(alpha=0.25)
    return ax


def plot_level_sweep_diagnostics(level_result: LevelSweepResult):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    plot_level_sweep_cdfs(level_result, ax=axes[0])

    if level_result.grid_trace:
        cutoffs = [x[0] for x in level_result.grid_trace]
        distances = [x[1] for x in level_result.grid_trace]
        dropped = [x[2] for x in level_result.grid_trace]
        axes[1].plot(cutoffs, distances, marker="o", color="#1f77b4", label="excess CDF distance")
        axes[1].axvline(level_result.cutoff, color="#d35400", linestyle="--", label="chosen cutoff")
        axes[1].scatter([level_result.cutoff], [level_result.d_after], color="#d35400", zorder=3)
        ax2 = axes[1].twinx()
        ax2.bar(cutoffs, dropped, width=0.06, alpha=0.18, color="#2c3e50", label="children dropped")
        axes[1].set_xlabel("cutoff")
        axes[1].set_ylabel("excess CDF distance")
        ax2.set_ylabel("children dropped")
        axes[1].invert_xaxis()
        axes[1].grid(alpha=0.25)
        lines1, labels1 = axes[1].get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        axes[1].legend(lines1 + lines2, labels1 + labels2, loc="best")
        axes[1].set_title(
            f"{level_result.level[0]} -> {level_result.level[1]} sweep"
        )

    fig.tight_layout()
    return fig
