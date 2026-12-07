import math

import anytree

from alphaquant.cluster.ml_reorder import _reorder_children_by_ml_score


def _gene_with_peptides(specs):
    gene = anytree.Node("G", type="gene", level="gene")
    for name, cluster, ml_score, excluded, fcfc, pval in specs:
        anytree.Node(name, parent=gene, type="seq", level="seq", cluster=cluster, ml_score=ml_score,
                     is_included=True, exclude_residual_decorrelation=excluded,
                     proteoform_fcfc=fcfc, proteoform_pval=pval)
    return gene


def _clusters(gene):
    return {child.name: child.cluster for child in gene.children}


NAN = float("nan")


def test_excluded_children_follow_their_cluster_when_main_cluster_changes():
    gene = _gene_with_peptides([
        ("down_a", 0, 1.0, False, NAN, NAN),
        ("down_b", 0, 1.0, True, NAN, NAN),
        ("down_c", 0, 1.0, True, NAN, NAN),
        ("down_d", 0, 1.0, True, NAN, NAN),
        ("up_a", 1, 1.0, False, 1.6, 1e-5),
        ("up_b", 1, 1.0, False, 1.6, 1e-5),
        ("up_c", 1, 1.0, False, 1.6, 1e-5),
    ])
    assert _reorder_children_by_ml_score(gene)
    clusters = _clusters(gene)
    assert {clusters[n] for n in ("up_a", "up_b", "up_c")} == {0}
    assert {clusters[n] for n in ("down_a", "down_b", "down_c", "down_d")} == {1}


def test_proteoform_stats_move_with_the_main_cluster():
    gene = _gene_with_peptides([
        ("down_a", 0, 1.0, False, NAN, NAN),
        ("down_b", 0, 1.0, True, NAN, NAN),
        ("up_a", 1, 1.0, False, 1.6, 1e-5),
        ("up_b", 1, 1.0, False, 1.6, 1e-5),
    ])
    _reorder_children_by_ml_score(gene)
    by_name = {child.name: child for child in gene.children}
    for name in ("up_a", "up_b"):
        assert math.isnan(by_name[name].proteoform_fcfc) and math.isnan(by_name[name].proteoform_pval)
    for name in ("down_a", "down_b"):
        assert by_name[name].proteoform_fcfc == -1.6 and by_name[name].proteoform_pval == 1e-5


def test_cluster_with_only_excluded_children_gets_next_free_id():
    gene = _gene_with_peptides([
        ("a", 0, 1.0, False, NAN, NAN),
        ("b", 0, 1.0, False, NAN, NAN),
        ("c", 1, 1.0, False, 1.0, 0.01),
        ("x", 2, 1.0, True, 2.0, 0.001),
    ])
    _reorder_children_by_ml_score(gene)
    assert _clusters(gene) == {"a": 0, "b": 0, "c": 1, "x": 2}


def test_no_change_when_main_cluster_stays():
    gene = _gene_with_peptides([
        ("a", 0, 1.0, False, NAN, NAN),
        ("b", 0, 1.0, True, NAN, NAN),
        ("c", 0, 1.0, False, NAN, NAN),
        ("d", 1, 1.0, False, 1.2, 0.01),
    ])
    _reorder_children_by_ml_score(gene)
    assert _clusters(gene) == {"a": 0, "b": 0, "c": 0, "d": 1}
    assert gene.children[3].proteoform_fcfc == 1.2
