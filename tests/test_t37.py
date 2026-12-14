import json

import numpy as np
import pytest
from t37_helpers import jplace

from phylobench.t37 import (
    fasta_records,
    mantel,
    midpoint_doc,
    placement_rows,
    r2_replicates,
    r_squared,
    replicate_runs,
    run_seed,
    sample_subset,
    square,
    tree_dir,
)

PPLACER_FIELDS = (
    "distal_length",
    "edge_num",
    "like_weight_ratio",
    "likelihood",
    "pendant_length",
)


def test_placement_rows_follow_the_declared_field_order():
    doc = json.loads(jplace([("q1", 3, 0.25, 0.5)], fields=PPLACER_FIELDS))
    assert placement_rows(doc) == [
        {"fragment_id": "q1", "edge_id": 3, "like_weight_ratio": 1.0,
         "distal_length": 0.25, "pendant_length": 0.5}
    ]  # fmt: skip


def test_placement_rows_expand_merged_names_and_keep_top_lwr():
    doc = json.loads(jplace([]))
    doc["placements"] = [
        {
            "p": [[1, -2.0, 0.3, 0.1, 0.1], [4, -1.0, 0.7, 0.2, 0.3]],
            "nm": [["a", 1], ["b", 1]],
        }
    ]
    rows = placement_rows(doc)
    assert [(r["fragment_id"], r["edge_id"], r["distal_length"]) for r in rows] == [
        ("a", 4, 0.2),
        ("b", 4, 0.2),
    ]


def test_fasta_records_map_sequence_to_name():
    assert fasta_records(">asv000001\nAAA\n>asv000002\nCCC\n") == {
        "AAA": "asv000001",
        "CCC": "asv000002",
    }
    with pytest.raises(ValueError):
        fasta_records("AAA\n>x\n")


def test_sample_subset_is_seeded_and_sorted():
    ids = [f"s{i:02d}" for i in range(20)]
    assert sample_subset(list(reversed(ids)), None, 0) == ids
    picked = sample_subset(ids, 5, 0)
    assert picked == sorted(picked) and len(set(picked)) == 5
    assert picked == sample_subset(list(reversed(ids)), 5, 0)
    with pytest.raises(ValueError):
        sample_subset(ids, 21, 0)


def _permanova_f(d, groups):
    n, labels = len(d), np.unique(groups)
    sst = (d[np.triu_indices(n, 1)] ** 2).sum() / n
    ssw = sum(
        (
            d[np.ix_(groups == g, groups == g)][np.triu_indices((groups == g).sum(), 1)]
            ** 2
        ).sum()
        / (groups == g).sum()
        for g in labels
    )
    k = len(labels)
    return ((sst - ssw) / (k - 1)) / (ssw / (n - k)), (sst - ssw) / sst


def test_r_squared_matches_between_over_total():
    rng = np.random.default_rng(1)
    pts = rng.normal(size=(12, 3))
    d = np.linalg.norm(pts[:, None] - pts[None], axis=2)
    groups = np.array([0] * 4 + [1] * 4 + [2] * 4)
    f, r2 = _permanova_f(d, groups)
    assert r_squared(f, 12, 3) == pytest.approx(r2)


def test_square_places_pairs_symmetrically():
    m = square(3, np.array([0, 0]), np.array([1, 2]), np.array([1.0, 2.0]))
    assert m.tolist() == [[0, 1, 2], [1, 0, 0], [2, 0, 0]]
    with pytest.raises(ValueError):
        square(2, np.array([0]), np.array([-1]), np.array([1.0]))


def test_mantel_r_is_pearson_of_upper_triangles():
    rng = np.random.default_rng(2)
    a, b = rng.random((15, 15)), rng.random((15, 15))
    x, y = a + a.T, a + a.T + 0.5 * (b + b.T)
    np.fill_diagonal(x, 0)
    np.fill_diagonal(y, 0)
    iu = np.triu_indices(15, 1)
    r, p = mantel(x, y, permutations=199, seed=0)
    assert r == pytest.approx(np.corrcoef(x[iu], y[iu])[0, 1])
    assert p == 1 / 200
    assert mantel(x, y, permutations=199, seed=0) == (r, p)


def test_run_seed_prefers_the_runs_own_seed():
    t37 = {"seed": 0, "runs": {"full": {}, "seed-3": {"seed": 3}}}
    assert (run_seed(t37, "full"), run_seed(t37, "seed-3")) == (0, 3)


def test_r2_replicates_pairs_gaps_by_seed():
    import pandas as pd

    permanova = pd.DataFrame(
        {
            "seed": [0, 0, 1, 1],
            "arm": ["bscampp", "sepp-prod", "bscampp", "sepp-prod"],
            "r2": [0.30, 0.20, 0.10, 0.15],
        }
    )
    out = r2_replicates(permanova).set_index("arm")
    assert list(out.index) == ["sepp-prod", "bscampp"]
    assert out.loc["bscampp", "gap_mean"] == pytest.approx(0.025)
    assert out.loc["bscampp", "gap_min"] == pytest.approx(-0.05)
    assert out.loc["bscampp", "seeds_above_reference"] == 1
    assert out.loc["sepp-prod", "r2_max"] == pytest.approx(0.20)


def test_midpoint_doc_maps_edges_by_split_onto_the_backbone():
    backbone = "((A:2,B:2):1,(C:1,D:4):1);"
    # Same topology, other rooting, other (negative) lengths, as APPLES-2 writes.
    arm_tree = "(C:0.5{0},(D:-0.1{1},(A:1{2},B:1{3}):0.3{4}):0.2{5}){6};"
    doc = {
        "version": 3,
        "fields": ["edge_num", "like_weight_ratio", "distal_length", "pendant_length"],
        "tree": arm_tree,
        "placements": [
            {"p": [[1, 1.0, 0.05, 0.7]], "n": ["q1"]},
            {"p": [[2, 1.0, 0.5, 0.2]], "n": ["q2"]},
        ],
    }
    out = midpoint_doc(doc, backbone)
    from phylobench.jplace import edge_numbered_tree

    _, edges = edge_numbered_tree(out["tree"])
    rows = {r["n"][0]: r["p"][0] for r in out["placements"]}
    assert edges[rows["q1"][0]].label == "D" and rows["q1"][2:] == [2.0, 0.0]
    assert edges[rows["q2"][0]].label == "A" and rows["q2"][2:] == [1.0, 0.0]


def test_midpoint_runs_read_their_own_trees_and_are_not_replicates():
    t37 = {"seed": 0, "runs": {"pilot": {"samples": 5}, "full": {},
                               "midpoint": {"insertion": "midpoint"},
                               "seed-1": {"seed": 1}}}  # fmt: skip
    assert tree_dir(t37, "midpoint") == "results/t37/trees-midpoint"
    assert tree_dir(t37, "seed-1") == "results/t37/trees"
    assert replicate_runs(t37) == ["full", "seed-1"]
