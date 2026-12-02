import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from phylobench.gg2 import query_source
from phylobench.summaries import source_split

ROOT = Path(__file__).parents[1]
SCRIPT = ROOT / "workflow" / "scripts" / "source_split_table.py"

QUERIES = ["G000000001", "G000000002", "MJ030-a", "MJ030-b", "other-1", "other-2"]


@pytest.mark.parametrize(
    ("name", "source"),
    [
        ("G000123456", "wol-genome"),
        ("G00012345", "other"),
        ("MJ030-2-barcode1", "mj-amplicon"),
        ("AB123456.1", "other"),
    ],
)
def test_query_source(name, source):
    assert query_source(name) == source


def accuracy(ref, tool, *, backbone="Bfull"):
    def cell(aln, arm, edge_dist):
        return pd.DataFrame(
            {
                "run_id": f"gg2/{backbone}/full-length/{aln}/{arm}",
                "query": QUERIES,
                "edge_dist": edge_dist,
            }
        )

    return pd.concat(
        [cell("raw", "sepp-prod", ref), cell("hmmalign", "bscampp", tool)],
        ignore_index=True,
    )


def groups():
    return pd.Series({q: q for q in QUERIES})


def test_split_gives_one_row_per_source_with_its_own_differences():
    ref = [0.0] * 6
    tool = [0.0, 0.0, 6.0, 6.0, 0.0, 6.0]
    table = source_split(accuracy(ref, tool), groups()).set_index("source")
    assert list(table.index) == ["wol-genome", "mj-amplicon", "other"]
    assert table["n"].tolist() == [2, 2, 2]
    assert table["within_diff"].tolist() == [0.0, -1.0, -0.5]
    assert table["mean"].tolist() == [0.0, 6.0, 3.0]
    assert set(table["arm"]) == {"bscampp"}


def test_source_without_queries_is_left_out():
    acc = accuracy([0.0] * 6, [0.0] * 6)
    acc = acc[~acc["query"].str.startswith("MJ")]
    table = source_split(acc, groups())
    assert list(table["source"]) == ["wol-genome", "other"]


def test_backbones_stay_separate():
    acc = pd.concat(
        [
            accuracy([0.0] * 6, [0.0] * 6, backbone="Bfull"),
            accuracy([0.0] * 6, [6.0] * 6, backbone="B10k"),
        ],
        ignore_index=True,
    )
    table = source_split(acc, groups())
    assert len(table) == 6
    assert table.groupby("backbone")["mean"].max().to_dict() == {
        "B10k": 6.0,
        "Bfull": 0.0,
    }


def test_script_prints_the_split_for_one_dataset(tmp_path):
    accuracy([0.0] * 6, [0.0, 0.0, 6.0, 6.0, 0.0, 6.0]).to_csv(
        tmp_path / "accuracy.tsv", sep="\t", index=False
    )
    pd.DataFrame({"leaf": QUERIES, "group": QUERIES, "query": 1}).to_csv(
        tmp_path / "heldout.tsv", sep="\t", index=False
    )
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--accuracy",
            str(tmp_path / "accuracy.tsv"),
            "--heldout",
            str(tmp_path / "heldout.tsv"),
        ],
        capture_output=True,
        text=True,
        env={**os.environ, "PYTHONPATH": str(ROOT / "src")},
    )
    assert result.returncode == 0, result.stderr
    assert "exploratory" in result.stdout
    for source in ("wol-genome", "mj-amplicon", "other"):
        assert source in result.stdout
