"""config/t34.yaml plans the Bfull* amplicon stage on gg2-mj (planning, dry run)."""

from collections import Counter
from pathlib import Path

import pytest
import yaml
from snakemake.utils import validate
from test_workflow_dag import build_repo, planned_blocks

from phylobench.tables import load_arms, plan_cells, run_specs

ROOT = Path(__file__).parents[1]
ARMS = load_arms(ROOT / "config" / "arms")
CELLS = {
    ("full-length", "raw", "sepp-prod"),
    ("V4-150", "raw", "sepp-prod"),
    ("full-length", "hmmalign", "bscampp"),
    ("V4-150", "hmmalign", "bscampp"),
    ("V4-150", "raw", "sepp-pinned"),
}
# After the S1 prep (me-tree, epa-ng model, backbone.hmm): the S2 dry run is 24 jobs,
# 10 of them on highmem (hmmalign 2, guppy_tog 3, place 5).
STAGE_COUNTS = {
    "extract_regions": 2,
    "hmmalign": 2,
    "mask_hmmalign": 2,
    "similarity": 2,
    "sepp_prod": 2,
    "sepp_pinned_place": 1,
    "bscampp_place": 2,
    "guppy_tog": 3,
    "evaluate": 5,
}
S1_PREP_COUNTS = {
    "refprep_me_tree": 1,
    "refprep_epa_ng_model": 1,
    "backbone_stockholm": 1,
    "hmmbuild": 1,
}
ABSENT = (
    "upp_align",
    "upp_queries",
    "oracle_region",
    "pplacer_place",
    "epa_ng_place",
    "dipper_r_place",
    "dipper_m_gpu_place",
    "dipper_m_place",
    "pplacer_scampp_place",
    "epa_ng_scampp_place",
    "bscampp_b5000_place",
    "apples2_place",
)


def load(name):
    return yaml.safe_load((ROOT / "config" / name).read_text())


def test_t34_config_validates():
    validate({**load("t34.yaml"), "arms": ARMS}, str(ROOT / "config" / "schema.yaml"))


def test_t34_plans_five_cells_on_gg2_mj_bfull_only():
    cells = plan_cells(load("t34.yaml"), ARMS)
    assert {(c.dataset, c.backbone) for c in cells} == {("gg2-mj", "Bfull")}
    assert {(c.region, c.aln, c.arm) for c in cells} == CELLS
    assert len(cells) == len(CELLS)
    assert Counter(c.arm for c in cells) == {
        "sepp-prod": 2,
        "bscampp": 2,
        "sepp-pinned": 1,
    }


def test_t34_sepp_pinned_runs_at_v4_150_only():
    cells = plan_cells(load("t34.yaml"), ARMS)
    assert {c.region for c in cells if c.arm == "sepp-pinned"} == {"V4-150"}


def test_t34_run_ids_overlap_no_earlier_stage():
    t34 = {c.run_id for c in plan_cells(load("t34.yaml"), ARMS)}
    for name in ("full.yaml", "t28.yaml", "t29.yaml", "t30.yaml"):
        assert not t34 & {c.run_id for c in plan_cells(load(name), ARMS)}


def test_run_specs_are_unique_with_one_hmmbuild_and_two_hmmaligns():
    specs = run_specs(load("t34.yaml"), ARMS)
    keys = [(s.run_id, s.phase) for s in specs]
    assert len(keys) == len(set(keys))
    aligns = [s for s in specs if s.phase == "align"]
    assert len([s for s in aligns if s.aln == "hmmalign"]) == 2
    assert len([s for s in aligns if s.region == ""]) == 1
    assert len([s for s in specs if s.phase == "ref-prep"]) == 1


@pytest.fixture(scope="module")
def blocks(tmp_path_factory):
    repo = tmp_path_factory.mktemp("t34")
    build_repo(repo)
    return planned_blocks(repo, "--configfile", "config/t34.yaml")


def test_dry_run_counts(blocks):
    expected = STAGE_COUNTS | S1_PREP_COUNTS | {"gg2_mj_build": 1}
    assert {rule: len(blocks[rule]) for rule in expected} == expected


def test_dry_run_plans_no_upp_oracle_or_excluded_arm(blocks):
    assert not [rule for rule in ABSENT if rule in blocks]


def test_dry_run_plans_only_the_gg2_mj_build(blocks):
    assert "gg2_build" not in blocks and "gg2_wol_build" not in blocks


def test_dry_run_reads_only_gg2_mj_bfull(blocks):
    for rule in (*STAGE_COUNTS, *S1_PREP_COUNTS):
        for block in blocks[rule]:
            assert "B10k" not in block and "gg2-wol" not in block, rule
            assert "/gg2/" not in block.replace("data/gg2/shipped", ""), rule
    for rule in ("sepp_prod", "sepp_pinned_place", "bscampp_place"):
        assert all("data/gg2-mj/Bfull/" in block for block in blocks[rule]), rule
