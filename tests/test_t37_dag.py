import yaml
from snakemake.utils import validate
from test_workflow_dag import ROOT, planned_blocks, repo  # noqa: F401

from phylobench.t37 import ARMS, tree_input

INPUTS = [tree_input(".", a)[2:] for a in ARMS] + [
    "queries.fasta",
    "emp_deblur_150bp.qc_filtered.biom",
    "emp_qiime_mapping_release1.tsv",
]


def test_t37_config_validates():
    config = yaml.safe_load((ROOT / "config" / "t37.yaml").read_text())
    validate(config, str(ROOT / "config" / "schema.yaml"))
    assert config["t37"]["depth"] == 1000 and config["t37"]["seed"] == 0


def test_t37_pilot_plans_only_t37_jobs(repo):  # noqa: F811
    (repo / "data" / "t37").mkdir(parents=True)
    for name in INPUTS:
        (repo / "data" / "t37" / name).touch()
    (repo / "t37.yaml").write_text((ROOT / "config" / "t37.yaml").read_text())
    blocks = planned_blocks(
        repo,
        "-c",
        "8",
        "--configfile",
        "t37.yaml",
        target="results/t37/pilot/procrustes.tsv",
    )
    assert {rule: len(jobs) for rule, jobs in blocks.items()} == {
        "t37_tree": 4,
        "t37_table": 1,
        "t37_beta": 4,
        "t37_compare": 1,
    }
    assert "--samples 500" in blocks["t37_table"][0]
