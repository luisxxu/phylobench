import h5py
import numpy as np
import pandas as pd
import pytest
from emp_helpers import run_script, write

from phylobench.qiita import METRICS

TREE = "((G1:1,G2:1):1,G3:1);\n"


def write_biom(path, ids, totals):
    """Observation CSR with one sample column; enough for qiita_queries.py."""
    with h5py.File(path, "w") as f:
        f.attrs["format-version"] = np.array([2, 1])
        f.create_dataset("observation/ids", data=np.array(ids, dtype="S"))
        f.create_dataset("observation/matrix/indptr", data=np.arange(len(ids) + 1))
        f.create_dataset("observation/matrix/data", data=np.array(totals, float))


def queries(tmp_path, ids, totals, *extra, tree=TREE):
    write_biom(tmp_path / "t.biom", ids, totals)
    return run_script(
        "qiita_queries.py",
        "--biom", tmp_path / "t.biom",
        "--backbone-tree", write(tmp_path / "tree.nwk", tree),
        "--out-fasta", tmp_path / "out" / "queries.fasta",
        "--out-names", tmp_path / "out" / "names.tsv",
        *extra,
    )  # fmt: skip


def test_queries_write_sorted_short_names(tmp_path):
    result = queries(tmp_path, ["TTT", "AAA", "GGG"], [1, 5, 3])
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "out" / "queries.fasta").read_text() == (
        ">asv000001\nAAA\n>asv000002\nGGG\n>asv000003\nTTT\n"
    )
    names = pd.read_csv(tmp_path / "out" / "names.tsv", sep="\t")
    assert names.to_dict("list") == {
        "name": ["asv000001", "asv000002", "asv000003"],
        "feature_id": ["AAA", "GGG", "TTT"],
    }
    assert "sha256" in result.stdout


def test_queries_top_keeps_most_abundant(tmp_path):
    result = queries(tmp_path, ["TTT", "AAA", "GGG"], [1, 5, 3], "--top", "2")
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "out" / "queries.fasta").read_text() == (
        ">asv000001\nAAA\n>asv000002\nGGG\n"
    )


@pytest.mark.parametrize(
    "ids, tree, message",
    [
        (["AAA", "AAA"], TREE, "not unique ACGT"),
        (["AAA", "NNN"], TREE, "not unique ACGT"),
        (["AAA"], "(asv000001:1,G2:1);\n", "collide"),
    ],
)
def test_queries_fail_loudly(tmp_path, ids, tree, message):
    result = queries(tmp_path, ids, [1] * len(ids), tree=tree)
    assert result.returncode != 0 and message in result.stderr


def write_coords(path, coords):
    frame = pd.DataFrame(coords, columns=[f"PC{i + 1}" for i in range(coords.shape[1])])
    frame.index = [f"s{i}" for i in range(len(coords))]
    frame.to_csv(path, sep="\t", index_label="sample_id")
    return path


def test_procrustes_writes_rows_and_plots(tmp_path):
    rng = np.random.default_rng(0)
    x = rng.normal(size=(12, 6))
    reference = write_coords(tmp_path / "ref.tsv", x)
    shuffled = write_coords(tmp_path / "other.tsv", 2 * x)
    other = pd.read_csv(shuffled, sep="\t").iloc[::-1]
    other.to_csv(shuffled, sep="\t", index=False)
    result = run_script(
        "qiita_procrustes.py", "--dataset", "qiita-1",
        "--pair", "unweighted_unifrac", reference, shuffled,
        "--pair", "weighted_normalized_unifrac", reference, reference,
        "--out-dir", tmp_path / "plots", "--out", tmp_path / "procrustes.tsv",
    )  # fmt: skip
    assert result.returncode == 0, result.stderr
    table = pd.read_csv(tmp_path / "procrustes.tsv", sep="\t")
    assert table["metric"].tolist() == list(METRICS)
    assert table["m2"].tolist() == pytest.approx([0, 0], abs=1e-12)
    assert set(table["dimensions"]) == {5} and set(table["n_samples"]) == {12}
    assert set(table["p"]) == {0.001} and set(table["permutations"]) == {999}
    for metric in table["metric"]:
        assert (tmp_path / "plots" / metric / "procrustes.png").stat().st_size > 0


def test_procrustes_rejects_different_samples(tmp_path):
    x = np.random.default_rng(0).normal(size=(6, 3))
    result = run_script(
        "qiita_procrustes.py", "--dataset", "qiita-1",
        "--pair", "unweighted_unifrac",
        write_coords(tmp_path / "a.tsv", x), write_coords(tmp_path / "b.tsv", x[:5]),
        "--out-dir", tmp_path, "--out", tmp_path / "p.tsv",
    )  # fmt: skip
    assert result.returncode != 0 and "different samples" in result.stderr
