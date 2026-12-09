import numpy as np
import pytest

from phylobench.qiita import (
    asv_failures,
    asv_table,
    placed_names,
    procrustes,
    procrustes_p,
    retained_rows,
    row_sums,
    tog_tree,
    top_ids,
)

X = np.array([[0.0, 0], [1, 0], [1, 2], [0, 3], [2, 1]])
Y = np.array([[1.0, 1], [2, 0.5], [3, 2], [0, 2], [2.5, 1.5]])
SCIPY_M2 = 0.4131944444444446  # scipy.spatial.procrustes(X, Y)[2], scipy 1.16.3


def test_asv_failures_flags_non_acgt_and_duplicates_once():
    assert asv_failures(["ACGT", "acgt", "ACGN", "ACGT", "ACGT", "TTTT"]) == [
        "acgt",
        "ACGN",
        "ACGT",
    ]
    assert asv_failures(["ACGT", "TACG" * 40]) == []


def test_row_sums_handles_empty_rows():
    indptr = np.array([0, 2, 2, 5])
    data = np.array([1.0, 2, 3, 4, 5])
    assert row_sums(indptr, data).tolist() == [3, 0, 12]


def test_top_ids_breaks_ties_by_id():
    ids = ["C", "A", "B", "D"]
    assert top_ids(ids, np.array([5, 7, 7, 1]), 3) == ["A", "B", "C"]
    with pytest.raises(ValueError, match="only 4"):
        top_ids(ids, np.array([5, 7, 7, 1]), 5)


def test_asv_table_names_sorted_ids():
    assert asv_table(["TT", "AA", "GG"]) == [
        ("asv000001", "AA"),
        ("asv000002", "GG"),
        ("asv000003", "TT"),
    ]


def test_placed_names_reads_leaves_only():
    newick = (
        "((asv000001:0.1,G000001:0.2)n1:0.3,"
        "(asv000002:1,'xasv000003':2,asv000010)asv000004:1,asv1234567:1);"
    )
    assert placed_names(newick) == {"asv000001", "asv000002", "asv000010"}


def test_retained_rows_count_asvs_and_reads_per_arm():
    totals = {"a": 10, "b": 30, "c": 60}
    rows = retained_rows(totals, {"sepp-prod": {"a", "b", "z"}, "bscampp": {"b", "c"}})
    assert [(r["arm"], r["asvs"], r["reads"]) for r in rows] == [
        ("sepp-prod", 2, 40),
        ("bscampp", 2, 90),
        ("all-arms", 1, 30),
    ]
    assert rows[2]["reads_fraction"] == pytest.approx(0.3)
    assert {(r["asvs_total"], r["reads_total"]) for r in rows} == {(3, 100)}


def test_tog_tree_points_at_each_arm_cell():
    assert tog_tree("qiita-1", "bscampp") == (
        "results/qiita-1/shipped/asv/hmmalign/bscampp/placements.tog.tre"
    )


def test_procrustes_matches_scipy_value():
    assert procrustes(X, Y)[2] == pytest.approx(SCIPY_M2)


def test_procrustes_is_zero_under_similarity_transforms():
    rng = np.random.default_rng(0)
    x = rng.normal(size=(20, 3))
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    reflect = np.diag([1.0, 1, -1])
    y = 3.5 * x @ q @ reflect + np.array([4.0, -2, 1])
    x_std, y_fit, m2 = procrustes(x, y)
    assert m2 == pytest.approx(0, abs=1e-12)
    assert np.allclose(x_std, y_fit)
    assert np.linalg.norm(x_std) == pytest.approx(1)


def test_procrustes_rejects_mismatched_or_flat_input():
    with pytest.raises(ValueError, match="shapes"):
        procrustes(X, Y[:4])
    with pytest.raises(ValueError, match="spread"):
        procrustes(np.ones((5, 2)), Y)


def test_procrustes_p_is_minimal_for_matched_ordinations_and_seeded():
    rng = np.random.default_rng(1)
    x = rng.normal(size=(30, 5))
    y = x + rng.normal(scale=0.01, size=x.shape)
    assert procrustes_p(x, y, permutations=99) == pytest.approx(0.01)
    noise = rng.normal(size=x.shape)
    p = procrustes_p(x, noise, permutations=99, seed=3)
    assert 0.01 < p <= 1
    assert p == procrustes_p(x, noise, permutations=99, seed=3)
