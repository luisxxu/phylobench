import hashlib

import duckdb
import numpy as np
import pandas as pd
import pytest
from emp_helpers import run_script, write
from t37_helpers import BACKBONE, EPA_FIELDS, NAMES, SEQS, jplace, write_biom

from phylobench.t37 import ARMS

ENGINE = ("--miint-version", "v1.2.1", "--memory-limit", "1GB", "--threads", "1")
SAMPLES = [f"s{i:02d}" for i in range(10)]
GROUPS = ["soil"] * 5 + ["gut"] * 5
EMPO_2 = {"soil": "Non-saline", "gut": "Animal"}
# asv000006 is left unplaced by apples2, so only asv000001-5 are shared.
PLACED = [(n, e, 0.5, 0.1) for n, e in zip(NAMES[:5], (0, 1, 3, 4, 5), strict=True)]
PLACEMENTS = {
    "sepp-prod": PLACED + [(NAMES[5], 2, 0.5, 0.1)],
    "bscampp": PLACED + [(NAMES[5], 2, 0.5, 0.1)],
    "apples2": PLACED[:4] + [(NAMES[4], 4, 0.5, -0.1)],
}
# apples2 writes its own least-squares backbone, negative lengths included.
APPLES_TREE = "((G1:1{0},G2:1{1}):1{2},(G3:1{3},G4:-0.5{4}):1{5}){6};"
# dipper-m is DIPPER's own insertion tree (phylobench.t37.NEWICK_ARMS).
DIPPER = (
    "(((G1:1,asv000002:0.4):0.5,(G2:1,asv000001:0.3):0.2):1,((G3:1,(asv000003:0.2,"
    "asv000006:0.2):0.1):0.5,(G4:2,(asv000004:0.1,asv000005:0.1):0.3):1):1);\n"
)
PPLACER_FIELDS = (
    "distal_length",
    "edge_num",
    "like_weight_ratio",
    "likelihood",
    "pendant_length",
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parquet(path):
    return duckdb.sql(f"SELECT * FROM read_parquet('{path}')").df()


def ok(result):
    assert result.returncode == 0, result.stderr + result.stdout
    return result


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("t37")
    rng = np.random.default_rng(0)
    counts = rng.integers(0, 6, size=(10, 7))
    counts[:5, :2] += 8
    counts[5:, 3:5] += 8
    counts[9] = 0
    counts[9, 0] = 2
    write_biom(tmp / "t.biom", SAMPLES, SEQS + ["G" * 30], counts)
    mapping = write(
        tmp / "map.tsv",
        "#SampleID\tempo_2\tempo_3\n"
        + "".join(f"{s}\t{EMPO_2[g]}\t{g}\n" for s, g in zip(SAMPLES, GROUPS)),
    )
    queries = write(
        tmp / "queries.fasta", "".join(f">{n}\n{s}\n" for n, s in zip(NAMES, SEQS))
    )
    for arm, rows in PLACEMENTS.items():
        fields = PPLACER_FIELDS if arm == "sepp-prod" else EPA_FIELDS
        tree = APPLES_TREE if arm == "apples2" else BACKBONE
        write(tmp / f"{arm}.jplace", jplace(rows, fields, tree))
        ok(run_script("t37_tree.py", "--input", tmp / f"{arm}.jplace", *ENGINE,
                      "--out", tmp / "trees" / f"{arm}.parquet"))  # fmt: skip
    write(tmp / "dipper-m.nwk", DIPPER)
    ok(run_script("t37_tree.py", "--input", tmp / "dipper-m.nwk", *ENGINE,
                  "--out", tmp / "trees" / "dipper-m.parquet"))  # fmt: skip
    table = ok(run_script(
        "t37_table.py", "--biom", tmp / "t.biom", "--biom-sha256", sha(tmp / "t.biom"),
        "--mapping", mapping, "--mapping-sha256", sha(mapping), "--queries", queries,
        *[x for a in ARMS for x in ("--tree", a, tmp / "trees" / f"{a}.parquet")],
        "--category", "empo_3", "--depth", "5", "--seed", "0", *ENGINE,
        "--out-table", tmp / "rarefied.parquet", "--out-metadata", tmp / "meta.parquet",
        "--out-retained", tmp / "retained.tsv",
    ))  # fmt: skip
    arms = []
    for arm in ARMS:
        ok(run_script(
            "t37_beta.py", "--arm", arm, "--table", tmp / "rarefied.parquet",
            "--tree", tmp / "trees" / f"{arm}.parquet",
            "--metadata", tmp / "meta.parquet",
            "--category", "empo_3", "--permutations", "19", "--seed", "0", *ENGINE,
            "--out-distances", tmp / f"{arm}.unifrac.parquet",
            "--out-pcoa", tmp / f"{arm}.pcoa.parquet",
            "--out-permanova", tmp / f"{arm}.permanova.tsv",
        ))  # fmt: skip
        arms += [
            "--arm",
            arm,
            *(
                tmp / f"{arm}.{k}"
                for k in ("unifrac.parquet", "pcoa.parquet", "permanova.tsv")
            ),
        ]
    ok(run_script(
        "t37_compare.py", *arms, "--permutations", "19", "--seed", "0", *ENGINE,
        "--out-permanova", tmp / "permanova.tsv", "--out-mantel", tmp / "mantel.tsv",
        "--out-procrustes", tmp / "procrustes.tsv",
    ))  # fmt: skip
    return tmp, table


def test_trees_insert_every_placed_query(run):
    tmp, _ = run
    tips = set(parquet(tmp / "trees" / "apples2.parquet").query("is_tip")["name"])
    assert tips == {"G1", "G2", "G3", "G4", *NAMES[:5]}


def test_negative_lengths_are_clamped_to_zero(run):
    tmp, _ = run
    tree = parquet(tmp / "trees" / "apples2.parquet")
    assert (tree["branch_length"].dropna() >= 0).all()
    assert tree.query("name == 'asv000005'")["branch_length"].item() == 0


def test_newick_arm_keeps_the_tools_own_tree(run):
    tmp, _ = run
    tree = parquet(tmp / "trees" / "dipper-m.parquet")
    assert set(tree.query("is_tip")["name"]) == {"G1", "G2", "G3", "G4", *NAMES}
    assert tree.query("name == 'asv000002'")["branch_length"].item() == 0.4


def test_table_keeps_shared_asvs_and_drops_shallow_samples(run):
    tmp, _ = run
    retained = pd.read_csv(tmp / "retained.tsv", sep="\t").set_index("stage")
    assert retained.loc["biom", "features"] == 7
    assert retained.loc["emp-100k", "features"] == 6
    assert retained.loc["placed-by-all-arms", "features"] == 5
    assert retained.loc["rarefied-5", "samples"] == 9
    table = parquet(tmp / "rarefied.parquet")
    assert set(table["feature_id"]) <= set(NAMES[:5])
    assert (table.groupby("sample_id")["value"].sum() == 5).all()


def test_table_refuses_a_wrong_checksum(run, tmp_path):
    tmp, _ = run
    result = run_script(
        "t37_table.py", "--biom", tmp / "t.biom", "--biom-sha256", "0" * 64,
        "--mapping", tmp / "map.tsv", "--mapping-sha256", "0" * 64,
        "--queries", tmp / "queries.fasta",
        "--tree", "sepp-prod", tmp / "trees" / "sepp-prod.parquet",
        "--category", "empo_3", "--depth", "5", "--seed", "0", *ENGINE,
        "--out-table", tmp_path / "a", "--out-metadata", tmp_path / "b",
        "--out-retained", tmp_path / "c",
    )  # fmt: skip
    assert result.returncode != 0 and "sha256" in result.stderr


def test_compare_reports_each_arm_against_sepp_prod(run):
    tmp, _ = run
    permanova = pd.read_csv(tmp / "permanova.tsv", sep="\t")
    assert list(permanova["arm"]) == list(ARMS)
    assert permanova["r2"].between(0, 1).all() and (permanova["samples"] == 9).all()
    mantel = pd.read_csv(tmp / "mantel.tsv", sep="\t").set_index("arm")
    procrustes = pd.read_csv(tmp / "procrustes.tsv", sep="\t").set_index("arm")
    assert (
        list(mantel.index)
        == ["bscampp", "apples2", "dipper-m"]
        == list(procrustes.index)
    )
    assert mantel.loc["bscampp", "r"] == pytest.approx(1)
    assert procrustes.loc["bscampp", "m2"] == pytest.approx(0, abs=1e-6)


def test_figures_are_written(run, tmp_path):
    tmp, _ = run
    ok(run_script(
        "t37_figures.py", "--results", tmp, "--mapping", tmp / "map.tsv",
        "--outdir", tmp_path,
    ))  # fmt: skip
    assert sorted(f.name for f in tmp_path.iterdir()) == [
        "t37_agreement.png",
        "t37_effect_sizes.png",
        "t37_habitat_signal.png",
        "t37_pcoa.png",
    ]


def test_replicates_summarise_every_seed(run, tmp_path):
    tmp, _ = run
    ok(run_script(
        "t37_replicates.py", "--run", "0", tmp, "--run", "1", tmp,
        "--out-table", tmp_path / "r2.tsv", "--out-figure", tmp_path / "r2.png",
    ))  # fmt: skip
    summary = pd.read_csv(tmp_path / "r2.tsv", sep="\t").set_index("arm")
    assert list(summary.index) == list(ARMS) and (summary["seeds"] == 2).all()
    assert (summary["gap_mean"].loc["sepp-prod"] == 0) and (
        tmp_path / "r2.png"
    ).exists()


@pytest.mark.parametrize("arm", ["apples2", "dipper-m"])
def test_midpoint_trees_share_the_backbone_with_pendant_zero(run, tmp_path, arm):
    tmp, _ = run
    source = tmp / ("dipper-m.nwk" if arm == "dipper-m" else f"{arm}.jplace")
    ok(run_script(
        "t37_tree.py", "--input", source,
        "--midpoint-backbone", tmp / "sepp-prod.jplace",
        "--queries", tmp / "queries.fasta", *ENGINE, "--out", tmp_path / "t.parquet",
    ))  # fmt: skip
    tree = parquet(tmp_path / "t.parquet")
    tips = tree.query("is_tip").set_index("name")["branch_length"]
    assert {"G1", "G2", "G3", "G4"} <= set(tips.index)
    assert tips.loc["G4"] == pytest.approx(1.0)  # half of G4's 2.0, by the backbone
    assert (tips.filter(like="asv") == 0).all()
