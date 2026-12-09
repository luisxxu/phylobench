import yaml
from snakemake.utils import validate
from test_profile import resources
from test_workflow_dag import ROOT, planned_blocks, repo  # noqa: F401

QIITA = """\
qiita:
  qiita-1:
    biom: qiita.biom
    depth: 10
"""
TARGET = "results/qiita/qiita-1/procrustes.tsv"
EXPECTED_JOBS = {
    "gg2_unzip": 1,
    "gg2_shipped_backbone": 3,
    "refprep_epa_ng_model": 1,
    "backbone_stockholm": 1,
    "hmmbuild": 1,
    "emp_backbone": 3,
    "emp_refprep": 1,
    "emp_hmm": 1,
    "qiita_queries": 1,
    "hmmalign": 1,
    "mask_hmmalign": 1,
    "sepp_prod": 1,
    "bscampp_place": 1,
    "guppy_tog": 2,
    "qiita_rarefy": 1,
    "qiita_beta": 4,
    "qiita_procrustes": 1,
}


def plan(repo, *args):  # noqa: F811
    (repo / "qiita.biom").touch()
    (repo / "qiita.yaml").write_text(QIITA)
    return planned_blocks(repo, *args, "--configfile", "qiita.yaml", target=TARGET)


def test_t35_config_validates():
    config = yaml.safe_load((ROOT / "config" / "t35.yaml").read_text())
    validate(config, str(ROOT / "config" / "schema.yaml"))
    assert config["qiita"]["qiita-11993"]["depth"] == 10000


def test_qiita_target_plans_one_ref_prep_on_the_shipped_reference(repo):  # noqa: F811
    blocks = plan(repo)
    assert {rule: len(jobs) for rule, jobs in blocks.items()} == EXPECTED_JOBS
    model = "results/ref-prep/gg2/shipped/epa-ng.model"
    assert model in blocks["refprep_epa_ng_model"][0]
    assert "results/gg2/shipped/align/backbone.hmm" in blocks["hmmbuild"][0]
    assert not [b for b in blocks["gg2_shipped_backbone"] if "sepp-reference/sepp" in b]
    assert (
        "results/qiita-1/shipped/asv/raw/sepp-prod/placements.jplace"
        in (blocks["sepp_prod"][0])
    )


def test_qiita_placements_run_on_highmem(repo):  # noqa: F811
    blocks = plan(
        repo, "-c", "2", "--profile", "profiles/slurm-highmem", "--executor", "local"
    )
    for rule in ("sepp_prod", "bscampp_place"):
        assert resources(blocks[rule][0])["slurm_partition"] == "highmem", rule
    for job in blocks["qiita_beta"]:
        assert resources(job)["mem_mb"] == "128000"
