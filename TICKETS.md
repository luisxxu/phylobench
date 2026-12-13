# Tickets

One ticket per PR. Move completed tickets to **## Done**. Ticket `T{N}` ↔ GitHub issue `#{N}` in the `phylobench` Project. Design rationale lives in [`design.md`](design.md) (v1) — read the cited sections before planning.

Numbers are never reused or renumbered. Merged or deferred tickets keep their number under **## Merged / Deferred** (issue labeled `deferred` or closed as merged).

Each ticket has: **Week**, **Description**, **Deliverables**, **Acceptance** (what QA checks), **Dependencies**, **Agent notes**.

**Wrapper DoD** (T10, T12, T14, T15, T26):
- [ ] `envs/<tool>.yaml` pinned per `design.md` §1.1 + lockfile (linux-64)
- [ ] `workflow/rules/<tool>.smk` + `config/arms/<arm>.yaml` — **add files only**; never edit shared config (T8 globs them; contract in [`docs/harness.md`](docs/harness.md) §7)
- [ ] Every tool call wrapped by `phylobench-measure` (T4); output normalized to jplace (or T25 adapter) and scored by T5
- [ ] Tool completes on the fixture with T6 ref-prep outputs, in the CI smoke matrix
- [ ] `docs/tools/<tool>.md`: exact command line, version, threads, license of executed engine, quirks

**Local vs CI gates:** agents run on macOS — locally run only `pytest`, `ruff check .`, `ruff format --check .`, `snakemake --lint`. The smoke test (real tool binaries) runs only in CI on `ubuntu-latest`; check it via `gh pr checks`. Unit tests must not require tool binaries.

---

## Open

### Week 2 — Ref-prep, alignment, smoke test, datasets

---

### Week 3 — Real data and pilot

---

### Week 5 — Report

---

### Post-T24 — Non-V4 regions and BSCAMPP follow-up

---

### Post-T34 — Downstream check

### T35: SEPP vs bscampp beta diversity on Qiita 11993 (exploratory) — closes #80
- **Week:** post-T34
- **Description:** Does swapping `sepp-prod` for `hmmalign/bscampp` change community-level conclusions on real V4 data? This is a downstream check of the T34 V4-150 result. Qiita study 11993 (Deblur V4-150, `all.biom` artifact 128091, 25,279 ASVs, 441 samples; `docs/datasets/qiita.md`) is placed on the as-shipped GG2 2022.10 SEPP reference, the production reference: a deliberate deviation from Bfull\*, since there is no held-out truth here. Then per arm: a `guppy tog` insertion tree; one shared rarefied table (ASVs placed by both arms, depth 10,000, seed 0); unweighted and weighted normalized UniFrac with the QIIME 2 2026.7 libraries; PCoA. Procrustes of bscampp onto sepp-prod (first 5 axes, M², 999-permutation p, seed 0, plot). **Exploratory: no pre-registered rule, no verdict.**
- **Plan review (user, 2026-12-09):**
  - The code lives in phylobench, not qiimeseq, so the placement rules are reused unchanged.
  - V4 only. 15278 and 14237 were dropped: their ASVs start like 341F V3 reads.
  - No usable public full-length 16S table exists on Qiita.
  - Depth 10,000.
  - A 500-ASV pilot runs first.
- **Deliverables:**
  - [ ] PR:
    - `phylobench.qiita` and `workflow/rules/qiita.smk`, with `gg2_shipped_backbone` and the `qiita_queries`, `qiita_rarefy`, `qiita_beta` and `qiita_procrustes` rules;
    - the four `workflow/scripts/qiita_*.py` scripts;
    - the `emp_*` link rules widened to `qiita-*`, and the global region constraint admits `asv`;
    - `qiita` in `config/schema.yaml`, and `config/t35.yaml`;
    - tests: `test_qiita.py`, `test_qiita_scripts.py` and `test_qiita_dag.py`;
    - docs: `docs/datasets/qiita.md` and `docs/runbook-t35.md`.
  - [ ] Cluster (user runs): S1 envs and dry run, S2 pilot, S3 full study
  - [ ] Close-out PR: `results.md` section with M², p, retained fractions and cost
- **Acceptance:**
  - `pytest`, `ruff` and `snakemake --lint` pass.
  - The DAG test plans exactly the documented jobs: one ref-prep and one HMM on `shipped`, no `extract_regions`, and both placements on `highmem` under `profiles/slurm-highmem`.
  - `phylobench.qiita.procrustes` equals `scipy.spatial.procrustes`.
- **Dependencies:** T19 (EMP link rules), T26, T34
- **Agent notes:**
  - The ecology rules run in `envs/qiime2.yaml` and are not harness-wrapped; cost comes from the placement and alignment `run.json` files.
  - The `qiime2` env scripts are not run in CI. They were checked locally against unifrac 1.5.1, scikit-bio 0.7.2 and biom-format 2.1.17.
  - Cost is about 10 node-hours (UNVERIFIED); stop at 30.

### T37: EMP beta diversity across placement arms (local, miint) — closes #85
- **Week:** post-T36
- **Description:** Do sepp-prod, bscampp, apples2 and dipper-m lead to the same community-level conclusions on real V4 data? The T22 `emp-100k` placements on Bfull\* (V4-150, hmmalign) are reused unchanged. Per arm, an insertion tree (top-LWR placement, miint `tree_resolve_placement`). One shared table: `emp-100k` ASVs ∩ the user's EMP qc_filtered BIOM ∩ ASVs placed by all four arms, samples with `empo_3`, rarefied once to 1,000 (seed 0). Per arm: unweighted UniFrac, PCoA (5 axes), PERMANOVA ~ `empo_3` (999 permutations, R² from pseudo-F). Each arm vs sepp-prod: Mantel (Pearson) and Procrustes (999 permutations). Engine: DuckDB 2.0.1 + miint v1.2.1. **Agreement, not accuracy; apples2 caveat (uDance-seeded truth). Exploratory: no pre-registered rule, no verdict.**
- **Plan review (user, 2026-12-12; plan pre-approved, choices made without review):**
  - User: EMP `emp-100k` on Bfull\*; arms sepp-prod, bscampp, apples2, dipper-m (CPU); depth 1,000, one seed (0); PERMANOVA on `empo_3`; the user's `emp_deblur_150bp.qc_filtered.biom` and `emp_qiime_mapping_release1.tsv` (sha256 pinned in `config/t37.yaml`).
  - User: runs locally on the Mac (cluster full) — a deviation from x86_64-only, for the ecology steps only; no placement tool runs locally.
  - Without review: Mantel and Procrustes are each arm vs sepp-prod (the production reference), not all pairs.
  - Without review: Mantel is numpy (`phylobench.t37.mantel`, scikit-bio's two-sided Pearson definition): miint `skb_mantel` needs an unpinned `skb-arrow` install via `uv`.
  - Without review: placements are parsed by `phylobench.jplace.top_placements`, not miint `read_jplace` (which assumes epa-ng field order and drops merged `nm` names).
  - Without review: the pilot is 500 samples drawn (seed 0) after rarefaction; PCoA 5 axes as in T35.
  - Without review (found in the pilot): dipper-m uses DIPPER's own `dipper.nwk` insertion tree, because the adapter's jplace has null distal/pendant lengths for every query.
  - Without review (found in the pilot): apples2's jplace carries its own least-squares backbone (116,256 of 654,153 edges negative; total length 2,151 vs 3,723 for sepp-prod/bscampp). It stays on its own tree, with negative branch lengths clamped to 0 and 249 placements clamped onto their edge; counts are logged per arm. Part of any apples2 difference is its backbone lengths, not only where it places.
- **Deliverables:**
  - [x] PR: `phylobench.t37`, `workflow/rules/t37.smk` (`t37_tree`, `t37_table`, `t37_beta`, `t37_compare`), `workflow/scripts/t37_*.py`, `t37` in `config/schema.yaml`, `config/t37.yaml`, `python-duckdb=2.0.1` in `envs/phylobench.yaml`, tests (`test_t37.py`, `test_t37_scripts.py`, `test_t37_dag.py`), `docs/runbook-t37.md`
  - [ ] Local run (S1 copy from Barnacle by the user, S2 pilot, S3 full)
  - [ ] Close-out PR: `results.md` section with the PERMANOVA, Mantel and Procrustes tables and `retained.tsv`
- **Acceptance:** `pytest`, `ruff` and `snakemake --lint` pass; the pilot target plans exactly 4 `t37_tree`, 1 `t37_table`, 4 `t37_beta`, 1 `t37_compare`; Mantel r equals the Pearson r of upper triangles.
- **Dependencies:** T19, T22, T35
- **Agent notes:** miint's version is checked on every connect; if the community repository serves a newer build for DuckDB 2.0.1, the scripts stop. UniFrac distances from miint are float32.

---

## Merged / Deferred

- **T9: pplacer wrapper** — merged into T10.
- **T11: pplacer-SCAMPP wrapper** — merged into T12.
- **T13: BSCAMPP wrapper** — merged into T12.
- **T17: RNAsim dataset** — deferred → optional *T17-lite* (one 10k panel, accuracy only) in W4 if on schedule; first cut otherwise. T16 simulated cross-check always runs.
- **T20: SARS-CoV-2 dataset** — deferred out of this cycle (user decision); high-similarity bins are filled on 16S (design §4).

---

## Done

<!-- Move tickets here once merged. Keep the T{N} prefix. -->

### T36: Lab-talk figures (SEPP vs bscampp)
- **Week:** post-T34
- **Description:** Four presentation figures from the archived result tables, no new runs: T22 overview (Bfull\*; `sepp-prod`, `bscampp`, `apples2`, `dipper-m`; duplicates and controls left out), T30 WoL genomes, T34 amplicons, each by primer region and by similarity bin at full-length and V4-150 (share within 3 edges with Wilson 95% intervals, unplaced = miss); and SEPP vs `bscampp` wall time and peak memory from T30/T34 (same Xeon Gold 6242 CPU). Illustrative; claims rest on `results.md`.
- **Deliverables:**
  - [x] `workflow/scripts/plot_lab_figures.py` (`--t22`, `--t30`, `--t34`, `--out`; writes PNG and SVG to `results/figures/lab/`)
  - [x] `workflow/scripts/plot_lab_diagrams.py`: two schematics on toy trees (how a read is placed; the hold-out-and-replace test with edge counting), no data
- **Dependencies:** T22, T30, T34

### T34: Amplicon held-out test (`gg2-mj`), V4-150 primary — closes #77
- **Week:** post-T33
- **Description:** T33 (exploratory) found the T22 `bscampp` full-length gap sits on `MJ*` UMI amplicon queries (+2.31 [+1.44, +3.16] edges, `results.md` Table 26) and that amplicon non-inferiority at V4-150 was not shown (lower bound -0.067, n = 656, 378 clusters). T34 is the pre-registered test: a new held-out set whose queries are only `MJ*` amplicon leaves of the shipped GG2 2022.10 reference. Dataset key `gg2-mj` (`data/gg2-mj/{Bfull,B10k}`), never pooled with `gg2` or `gg2-wol`. Design: `design.md` sections 3, 4, 9; procedure: `docs/gg2.md`; cluster steps and S0 gates: `docs/runbook-t34.md`. **The choice of V4-150 as the primary region was made after seeing T33; it is justified by use case (Qiita ASVs are V4-150-like) and is not blind.** Full-length is a pre-registered secondary reported with equal prominence.
- **Truth wording (user, 2026-12-02, Q1 A):** "MJ-leaf 16S position in GG2 (uDance)". The published GG2 method puts new full-length 16S sequences, MJ leaves among them, into a fixed genome backbone with uDance (an ML inference that, unlike placement, also infers the relationship of existing sequences); the passage is quoted in `docs/gg2.md`; the user read it and confirmed (A) on 2026-12-02 ("GO, (A) stands"). The truth is not independent of 16S signal, and GG2 truth was seeded by uDance, which used APPLES-2: the apples2 caveat stays on every row.
- **Pre-registration (frozen in PR1, before any gg2-mj data exists):**
  - Data `gg2-mj`; queries, singletons and >=99.9 seeds only `gg2.query_source == "mj-amplicon"`. Seed 2034. N = 10,000; 6,000 if 60,000 <= MJ leaves < 100,000; STOP if < 60,000 (G1).
  - Clades: monophyletic taxa of 25 to 2,000 leaves with >= 5 MJ members, held out whole; up to 25 MJ members per clade are queries; clade counts phylum 6, class 9, order 12, family 18, genus 18 (`MJ_RANKS`; S0 may change them only under G3). Singletons = N minus the clade queries. Bfull\* = shipped minus held-out leaves, duplicate rows removed. No T22 query is excluded by design; the overlap with `data/gg2/heldout.tsv` is reported, not excluded. B10k\* is a by-product of the shared build script and is never run.
  - Cells (5): `raw/sepp-prod` (reference) and `hmmalign/bscampp` at V4-150 and full-length; `raw/sepp-pinned` (version-drift control) at V4-150 only. Bfull\* only. No COST arm, no other region (MJ amplicons lack 27F/1492R). All place, align and convert jobs on `highmem` (Xeon Gold 6242), 16 threads, one task.
  - **Primary:** `hmmalign/bscampp` minus `raw/sepp-prod` at V4-150, paired difference in the fraction of queries within 3 edges (`summaries.within_k_difference`); cluster bootstrap over held-out groups (a clade is one cluster, a singleton its own), B = 10,000, seed 0; an unplaced or DNF challenger query is a miss; a DNF reference makes it undecidable; **non-inferior** iff the one-sided 95% lower bound is above -0.02.
  - **Headline wording:** "as accurate as production SEPP on amplicon queries at V4-150" iff non-inferior; else "not shown" or "undecidable". The wording always states the query mix (up to about 16% held-out-clade queries, the rest singleton MJ leaves whose near neighbours stay in the backbone) and the truth caveat.
  - **Secondary:** the same statistic at full-length, reported with equal prominence. **Control:** `sepp-pinned` minus `sepp-prod` at V4-150.
  - **Descriptive (no verdict):** mean edge-distance difference with a per-query bootstrap CI; the 0.25-edge gate printed "undecidable"; the G-only skeleton exact-edge (k = 0) difference; per-similarity-bin tables (the low-similarity bins are the clade queries; bins under 100 queries are flagged, never padded; never pooled across backbone sizes); exclusions; cost (Xeon 6242).
  - **S0 stop/go (read-only probe `probe_wol.py --source mj`):** T0 informational archive read (T33 apples2 amplicon rows; never decides). G1 MJ >= 100,000 -> N 10,000; 60,000 to 99,999 -> 6,000; below -> STOP. G2 human review of the MJ label shapes plus the count of MJ leaves with no lineage (> 1% is REVIEW); STOP if one record is split into copies. G3 STOP if the draw fails, `singletons_ok` is false or clade queries < 200 (each drawn clade gives >= 5); a per-rank shortfall changes `MJ_RANKS` in PR1. G4 V4-150 primer-matched (515F and 806R both present, first 150 nt after 515F) on >= 80% of MJ rows, else STOP and ask the user (no column-window fallback; `V4-150c` is a proxy, not an amplicon). G5 all highmem nodes Xeon Gold 6242, else pin the node.
  - No interim looks, no reruns. OOM or timeout is a DNF row. Stop at 80 node-hours.
  - **Power (UNVERIFIED, arithmetic only; no power gate):** SE of the within-3 difference from T33 (n 656, 378 clusters, SE 0.0371) and T30 (V4-150 n 2,703, SE 0.0095); P(non-inferior) = Phi((true diff + 0.02) / SE - 1.645). At N = 10,000 (V4-150 n about 9,230; up to 1,575 clade queries, about 16% of N): SE 0.0099 (conservative, T33 design effect) to 0.0051 (optimistic, T30); power at true diff 0: 0.65 to 0.99; at -0.006 (T33 point estimate): 0.41 to 0.86. A variance split (singleton variance 0.25, an upper bound; clade queries at T33's n x SE^2 = 0.90) gives SE about 0.0062, power 0.94 at 0 and 0.73 at -0.006 with all 1,575 clade queries drawn (0.96 and 0.78 at 945; the singleton variance is UNVERIFIED). Power at full-length (n 10,000) 0.68 to 0.99 at diff 0, about 0.01 if T33's -0.025 is real. At N = 6,000 (fallback; V4-150 n 5,538, clade share up to 26%): SE 0.0127 to 0.0066, power 0.47 to 0.92 at diff 0. Expected power at V4-150 is reported as the range 0.4 to 0.99.
  - **Outcome mapping into `results.md` (PR2):** non-inferior -> "bscampp is the recommended replacement candidate for V4 amplicon placement, under the truth caveat and the stated query mix; the full-length amplicon result is stated beside it"; not shown -> "amplicon non-inferiority not shown; effect and CI reported; recommendation stays limited to genome-derived queries"; undecidable is reported as such. Adoption is the user's decision; licenses are flagged only (bscampp executes EPA-ng, AGPL-3).
- **Plan review (user-approved 2026-12-02, "Approve, cap 25"):**
  - Q1 truth label: (A) "MJ-leaf 16S position in GG2 (uDance)" with the circularity and apples2 caveats; switch to "concordance" wording only if the user reads the paper passage differently.
  - Q2 headline region: V4-150 alone, disclosed as chosen after T33; full-length secondary, equally prominent.
  - Q3 N: 10,000; fallback 6,000; STOP below 60,000 MJ leaves.
  - Q4 per-clade cap: **25** (not 5), ranks 6/9/12/18/18, `MJ_PER_CLADE = 25`; up to 63 x 25 = 1,575 clade queries, about 16% of N = 10,000.
  - Q5 COST arms: none.
  - Q6 `sepp-pinned`: V4-150 only; 5 cells (`exclude` entry `{arm: [sepp-pinned], region: [full-length]}`).
  - Q7 extra regions: none.
  - Q8 B10k\*: built by the shared script, never run.
  - Q9 T22 queries: not excluded; overlap reported.
  - Q10 seed: 2034.
  - Q11 T30 G-truth finding (G truth may be DEPP insertion into a fixed WoL2 backbone, UNVERIFIED): recorded in T34 docs and one caveat line in `results.md` Section 8; no T30 reanalysis.
  - Q12 power gate: none.
- **Deliverables:**
  - [x] PR1 (merges only after an S0 go): `gg2.py` MJ constants, `mj_n_queries`, `mj_options`; `build_gg2.py --mj`; `gg2_mj_build`; `wol.py` keyword-configurable `clade_capacity` / `dry_run_capacity`, MJ helpers and verdicts; `probe_wol.py --source mj`; `decision_table.py --headline-regions`; `config/t34.yaml`; tests (`tests/test_t34_config.py` and the extended gg2, wol, decision-table, DAG tests); `design.md`, `docs/gg2.md`, `docs/runbook-t34.md`
  - [x] Cluster (user runs): S0 probe, S1 build and prep, S2 run, tables, archive
  - [x] PR2: `results.md` Section 11 (Tables 27 to 29), Summary, Section 7 item 7 per the outcome mapping (item 6 kept for genome queries), Section 8 caveats; `docs/gg2.md` checksums; T30 runbook params note corrected; close out
  - [x] Result (2026-12-05, at `ab7aef4`, 11.2 node-hours, no DNF; archive `t34-final/`): V4-150 `bscampp` minus `sepp-prod` within-3 +0.0276 (lower +0.0175), **non-inferior**: as accurate as production SEPP on amplicon queries at V4-150; full-length -0.0511 (lower -0.0612), **not shown**; control `sepp-pinned` -0.0002 (-0.0026). `bscampp` 0.28 of SEPP's end-to-end time and 0.22 of its peak memory at V4-150
- **Acceptance:** `pytest`, `ruff`, `snakemake --lint` pass; `config/t34.yaml` plans exactly the 5 cells and the dry run counts in `docs/runbook-t34.md`; `eligible=None` still reproduces the T22 draw; a dry run of `data/gg2-mj/MANIFEST.tsv` plans `gg2_mj_build` and not `gg2_build`; PR1 merges only after an S0 go.
- **Dependencies:** T22, T30, T31, T33
- **Agent notes:** Cost (UNVERIFIED, from T22 and T30 Table 25): about 17 to 20 node-hours, stop 80 (T30 was 23.2 node-hours for 37 cells). The user runs everything on the cluster.

### T33: Split the T22 bscampp gap by query source (exploratory) — closes #74
- **Week:** post-T32
- **Description:** T22 found `bscampp` +2.26 [+1.44, +3.12] edges worse than `sepp-prod` at gg2 Bfull\* full-length (`results.md` Table 5); T30 found it equal on WoL genome queries (`results.md` Section 10). 711 of the 1,000 T22 sources are `MJ*` UMI amplicons, closer to what Qiita users place. Re-read the existing T22 `accuracy.tsv` split by query source (`gg2.query_source`: `wol-genome` `^G\d{9}$`, `mj-amplicon` `MJ*`, `other`): per source, backbone, region and arm, the within-3 difference against `sepp-prod` (cluster bootstrap, as T30) and the mean edge-distance difference (per-query bootstrap, as T22). No new placement run. **Exploratory**: the split was chosen after seeing T22 and T30; descriptive, never a verdict.
- **Deliverables:**
  - [x] `gg2.query_source`, `summaries.source_split`, `workflow/scripts/source_split_table.py`, `tests/test_source_split.py`
  - [x] Cluster run on the T22 archive (2026-12-02, at `d3945d0`, code identical to merge `deaafea`; T22 `accuracy.tsv` sha256 `4fa33d9a...` as in `results.md`; archive `t33-final/source-split.txt` sha256 `7148914f...`)
  - [x] Result (`results.md` Table 26): T22 gg2 Bfull\* full-length `bscampp` minus `sepp-prod` is +2.31 [+1.44, +3.16] edges on `MJ*` amplicons (711), +2.86 [+0.37, +5.87] on other leaves (208), +0.28 [-1.12, +1.81] on WoL genomes (81); the same amplicon gap for `epa-ng-scampp` and `pplacer-scampp`; no comparable gap at V4-150, but amplicon non-inferiority not shown (lower bound -0.067). Summary, Section 7 item 6 and Section 8 updated
- **Dependencies:** T22, T30, T32

### T32: Report update with the T28-T31 results — closes #72
- **Week:** post-T30
- **Description:** `results.md` (T24) was written from T22 data. Add the T28 to T31 follow-up, above all the T30 Bfull\* confirmation on WoL genome queries, and update the Summary, Recommendation and Caveats. Docs only (user decision 2026-12-02, option A): the T30 tables are quoted from the checksum-verified `t30-final` archive with their sha256s; the 22 generated T22 tables and `tests/test_report.py` are unchanged.
- **Deliverables:**
  - [x] `results.md` Section 10: design and rule, B10k\* screen (T28/T29), Table 23 headline, Table 24 `bscampp` per region, COST rows, Table 25 cost (Xeon Gold 6242), T22 against T30
  - [x] Summary bullet, Section 7 item 6 (recommendation: `bscampp` as the replacement candidate; adoption is the user's decision; licenses flagged only), Section 8 caveats (T30 queries reused, T22 against T30)
- **Acceptance:** `pytest`, `ruff`, `snakemake --lint` pass; every T30 number in `results.md` matches the archived T30 outputs; T22 tables unchanged.
- **Dependencies:** T24, T30

### T30: Bfull\* confirmation on `gg2-wol` (conditional on T28/T29) — closes #61
- **Week:** post-T24
- **Description:** Bfull\* confirmation on the T31 `gg2-wol` set (a fresh draw relative to T22, so confirmatory), with the criteria below fixed in the T31 PR, before any gg2-wol data exists. Core arms (fixed now): sepp-prod, sepp-pinned, bscampp. Up to 2 extra challengers if their B10k\* full-length within-3 lower bound is above -2 pp, labelled "selected at B10k\* on the same queries" (not confirmatory; no query split). T28 result (2026-11-12): none qualify (best -4.4 pp); T28 S1 sepp-prod full-length peak 96 GiB x 2.9 = 278 GiB, under the stop. All place/align jobs run on one `highmem` CPU model, `cpu_model` recorded, cost compared only within it (T22: SEPP rows ran on Xeon 6242, challengers on EPYC 7302). Stop and ask if T28 S1 sepp-prod full-length peak x 2.9 exceeds 1,400 GB (T22: 102 GB at B10k\*, 277 GB at Bfull\* with 1,000 queries).
- **Pre-registered criteria (user decision 2026-11-06, `design.md` sections 3 and 9):**
  - Primary, per region: paired difference in the fraction of queries within 3 edges (challenger minus sepp-prod); cluster bootstrap over held-out groups (a clade is one cluster, a singleton its own), B = 10,000, seed 0; unplaced/DNF = miss; a DNF reference makes the region undecidable. **Non-inferior** iff the one-sided 95% lower bound is above -2 percentage points (delta = 2 pp).
  - Headline "as accurate as production SEPP" iff non-inferior at both full-length and V4-150 (expected joint power about 65% at N = 3,000, stated up front).
  - Secondary: mean edge-distance difference with its CI; the 0.25-edge gate is reported and stated undecidable; G-only skeleton exact-edge difference (backbone-node to skeleton-node map precomputed once per backbone, then `edge_distance`; pure, tested; `results/skeleton.tsv`); per-bin results are descriptive. No "truth-sensitive" flag.
  - Truth wording "G-leaf genome position in GG2"; uDance WoL2-topology fixedness UNVERIFIED; the apples2 caveat stays.
- **Bfull\* cost amendment (user, 2026-11-13; written before any T29 result):** harness wall time and peak memory at Bfull\* on `gg2-wol` for every T28 arm and T29 lever; every cost-phase job (align, place, convert) runs on `highmem` (Intel Xeon Gold 6242) and cost is compared only within it. Core arms as above, frozen 9 regions. COST cells, full-length and V4-150, accuracy descriptive and never a verdict whatever T29 finds: hmmalign `pplacer-scampp`, `epa-ng-scampp`, `bscampp-b5000`, `apples2`, `dipper-m`; upp `bscampp` iff the T29 S0b probe is GO; upp `bscampp-b5000` iff also T29 S2 ran. Not at Bfull\*: `dipper-m-gpu` (GPU, T22 row stands), `pplacer` (T22 capped row stands), `epa-ng`, `dipper-r` (B10k\*-only). An unsized S0b is reported as the upp Bfull\* evidence. The "up to 2 extra challengers" rule above is read as the T28 screen.
- **Pairing (user, 2026-11-13):** `hmmalign/bscampp` (core) and `hmmalign/bscampp-b5000` (COST) run on Xeon 6242 `highmem` in the same stage as their `upp/bscampp` and `upp/bscampp-b5000` twins, so the UPP cost and accuracy trade-off is read on one CPU model. The T30 cost table prints each upp cell beside its hmmalign twin (align: `hmmbuild` + `hmmalign` vs UPP; place; e2e; peak memory) with the within-3 difference upp minus hmmalign. (upp part superseded: see T29 outcome)
- **T29 outcome (recorded before any gg2-wol Bfull\* data):** S0b was unsized (B2: timeout at 8,402 s for 300 queries, Xeon 6242 on `b-cn-25`, peak 31,102 MB; `docs/runbook-t29.md`) and S2 did not run, so there is no `aln=upp` cell. The S0b row is reported as the upp Bfull\* evidence in the T30 cost table. The Pairing upp twins drop out; `bscampp` (core) and `bscampp-b5000` (COST) still run on Xeon 6242 in the same stage. Cells: 27 core + 10 COST = 37.
- **Plan review (user-approved 2026-11-20):** runbook `docs/runbook-t30.md`; profile `slurm-highmem` (`hmmalign` and `guppy_tog` shared, place rules exclusive, all on `highmem` `b-cn-25`/`b-cn-26` Xeon Gold 6242, `tasks: 1`; the post-run `sacct` NTasks check is the guard); 80 node-hour stop (estimate 25 to 35, UNVERIFIED); a post-run `cpu_model` STOP; skeleton definition in `design.md` section 3. Impl PR `Refs #61`, then the cluster run on the merge SHA, then a close-out PR `Closes #61`.
- **Deliverables / Acceptance (checklist):**
  - [x] T29 outcome recorded (above)
  - [x] `config/t30.yaml` (37 cells) + `tests/test_t30_config.py`
  - [x] `profiles/slurm-highmem` + `tests/test_profile.py`
  - [x] `phylobench.skeleton` + `skeleton_table.py` + tests
  - [x] `summaries.decision_table` / `headline` + `decision_table.py` + tests
  - [x] `docs/runbook-t30.md`, `design.md` section 3 skeleton sentence, `docs/cluster.md` highmem and NTasks facts
  - [x] Cluster run (2026-11-25; 134 jobs, `check_stage.py` PASS, 23.2 node-hours, 72 srun steps all NTasks 1, 72 cost rows all Xeon Gold 6242; archive `t30-final`)
  - [x] Result (`docs/runbook-t30.md`): `sepp-pinned` and `bscampp` are both **as accurate as production SEPP** at Bfull\* (bscampp full-length -0.0010, lower -0.0193; V4-150 +0.0692, lower +0.0535; non-inferior in all 9 regions). `bscampp` full-length e2e 2,239 s and 23 GB against 8,806 s and 280 GB for `sepp-prod` (Xeon 6242). `apples2` convert DNF (guppy negative internal edge), as in T22
- **Dependencies:** T28, T29, T31

### T29: Accuracy levers at B10k\* — closes #60
- **Week:** post-T24
- **Description:** (a) UPP alignment (bioconda sepp 4.5.6, already pinned in `envs/sepp.yaml`) as aln `upp`, bscampp only (other arms excluded), measured `align` phase, masked to backbone columns (UPP may insert columns); flags and fixed-backbone support verified from the installed package in an S0 probe first; (b) `bscampp-b5000` (`-b 5000 -V 5`) with hmmalign only; b5000 x upp only if both show an effect; optional -V 10 probe. `evaluate.smk` is parameterized by aln (it hard-codes hmmalign). No WITCH (bundled binaries), no oracle at Bfull\*. An alignment lever, not production parity.
- **Deliverables / Acceptance:** to be scoped in plan review (UPP rule, masking unit test, e2e cost in `summaries`/`tables`, `docs/tools/upp.md`, `LICENSES.md` UPP GPL-3, CI smoke only if UPP runs on the tiny fixture in under a minute).
- **T31 amendment (2026-11-06):** runs on `gg2-wol` at B10k\* only, over T28's frozen region list: UPP align for bscampp and `bscampp-b5000`, same non-inferiority statistic as T30.
- **Plan review (2026-11-13, user-approved):** `docs/runbook-t29.md`. S1 = 36 cells (18 reused from T28: `raw/sepp-prod`, `hmmalign/bscampp`; 18 new: `upp/bscampp`, `hmmalign/bscampp-b5000`); gated S2 adds `upp/bscampp-b5000` (+9). A lever is shown iff at full-length its paired within-3 difference against `hmmalign/bscampp` has a one-sided 95% lower bound above 0 (`within_k_table.py --reference hmmalign/bscampp --margin 0`); S2 runs iff both are shown. Exploratory: the same queries revealed the T28 bscampp deficit. `evaluate` is already `{aln}`-parameterized (only `tables.run_specs` and `summaries.end_to_end` hard-coded hmmalign). S0 pinned UPP at `-A 100` (`-A 10` timed out).
- **Deliverables / Acceptance (checklist):**
  - [x] S0 (U1 to U7) recorded in `docs/tools/upp.md`
  - [x] S0b (Bfull\* UPP sizing, B1 to B4) recorded in `docs/runbook-t29.md`: B2 unsized (timeout at 8,402 s, Xeon 6242); the first attempt was void (4 tasks without `-n 1`), runbook fixed
  - [x] T30 amendment text (below)
  - [x] `upp.smk`, `regions.upp_query_rows` + tests, schema `upp`
  - [x] `bscampp-b5000` arm and rule; historical configs exclude it
  - [x] `run_specs`, `end_to_end`, `within_k_difference(reference, margin)`, `within_k_table.py --reference/--margin`
  - [x] `config/t29.yaml` (36), `config/t29-combo.yaml` (+9), DAG tests
  - [x] `docs/tools/upp.md`, `docs/tools/bscampp.md`, `LICENSES.md`, `design.md`
  - [x] CI smoke green, including the `upp/bscampp` exact-count check
  - [x] Cluster S1 (2026-11-19; 75 jobs, `check_stage.py` PASS, 2.8 node-hours; 18 reused cells identical; archive `t29-final`); S2 not run (gate 1 of 2)
  - [x] Result (exploratory, `docs/runbook-t29.md`): at full-length `bscampp-b5000` shown (+0.016, lower +0.0068), `upp` not shown (+0.0047, lower -0.0007); none non-inferior to sepp-prod (b5000 -0.014, upp -0.025, bscampp -0.030); `upp/bscampp` e2e 3,248 s vs 741 s sepp-prod; T30 unchanged, no upp cell
- **Dependencies:** T28 (regions), T22, T31
- **Agent notes:** B10k\* only; T29 sizes UPP at Bfull\* only through the S0b probe.

### T28: Column-window regions (non-V4 support) — closes #59
- **Week:** post-T24
- **Description:** In T22 the six non-V4 regions keep only 46 to 921 of 1,000 queries (V1-V2 153, V1-V3 144, V7-V9 46, against 879 to 921 for V3-V4, V4-150, V4-V5, V5-V6, V6-V8): 711 of the 1,000 sources are MJ0* UMI amplicons without the 27F/1492R primer sites. Primer-trimming of those reads is a hypothesis, UNVERIFIED until the S0 check of `exclusion_counts.tsv` on the cluster. T28 adds a column-window variant of each amplicon region (`V4-150c`, `V3-V4c`, `V1-V2c`, `V1-V3c`, `V4-V5c`, `V5-V6c`, `V6-V8c`, `V7-V9c`) that cuts each query by alignment columns from its shipped aligned row, so a query without primers but covering the window is kept. Labelled the **column-window proxy**: real amplicons start and stop at primers. The primer-matched regions and every T22 output stay untouched and are never pooled with the `c` regions.
- **Window rule (pre-registered):** per region, over the queries' shipped aligned rows that have both primer hits (`regions.amplicon_span`, so V4-150c is the same 150 nt after 515F), window = [median start column, median end column) (`median_low`, integer columns) of the primer-delimited amplicon projected onto columns; window length = median residue count inside the window over those rows.
- **Tolerance (pre-registered, constant across regions):** a query is kept when its non-gap residues inside the window are >= 0.9 x window length (`COVERAGE_TOLERANCE`); the rest are excluded and counted in `exclusion_counts.tsv` as `window coverage below tolerance`.
- **Deliverables:**
  - [x] `regions.column_window`, `regions.cut_column_window`, `COLUMN_REGIONS`; `extract_regions.py --aligned`; region wildcard and schema enum extended (`align.smk`, `config/schema.yaml`)
  - [x] `config/t28.yaml` + `t28-b10k.yaml` (S1) + `t28-bfull.yaml` (S2): sepp-prod, sepp-pinned, bscampp (hmmalign), 8 `c` regions, gg2 only; 24 cells per backbone, 48 in all; T22 rows are reused, nothing is rerun (superseded by the T31 amendment: the overlays are removed)
  - [x] `docs/gg2.md` section, `docs/runbook-t28.md` (S0 exclusion-count check, S1, S2, collect, gates, checksum + copy)
  - [x] Unit tests: window, tolerance edges, exclusion counts, primerless-but-covering query kept, V4-150c length, originals unchanged; overlay cell counts and dry-run DAG
  - [x] ~~Cluster runs S0, S1, S2~~ superseded by the T31 amendment
- **Acceptance:** `pytest`, `ruff`, `snakemake --lint` and the smoke dry run pass; each T28 dry run plans only `c` cells; `check_stage.py` passes per stage; exclusion counts per `c` region are reported next to the primer-matched ones.
- **Pre-registered reporting criteria (defaults, user may change before S1):**
  - The 0.25-edge mean gate (design section 6) is reported per region and backbone and is stated up front as undecidable at Bfull\* (about 11k to 141k paired queries would be needed for a +-0.25 half-width, against under 1,000 per region).
  - Co-primary: fraction of queries within 3 edges of the truth, bscampp non-inferior to sepp-prod by delta = 2 percentage points (paired per-query bootstrap, upper CI). Labelled **exploratory, chosen after T22**: k = 3 was picked after seeing T22 data, and the sources are reused.
  - Per-region verdicts with CIs; "undecidable" is an allowed outcome; no all-regions rule. Every result is exploratory while the 1,000 sources are reused.
- **T31 amendment (2026-11-06):** T28's remaining work runs on `gg2-wol` at B10k\* only, exploratory; T22's set is not run (T22 numbers stay as published). Regions: full-length, V4-150, and every primer region with >= 1,000 queries after S0, else its `c` twin if that has >= 1,000 (primer wins); this freezes the T30 region list. Arms: sepp-prod, sepp-pinned, bscampp, pplacer-scampp, epa-ng-scampp (hmmalign). The reporting criteria below are replaced by the T30 rule (`design.md` section 3): within-3-edges non-inferiority with a cluster bootstrap over held-out groups, the 0.25 gate secondary and undecidable.
  - [x] gg2-wol config (B10k\*, 9 regions, 5 arms, 45 cells; `config/t28.yaml` replaces the gg2 overlays) and `docs/runbook-t28.md` (S0 region rule with a STOP if `V7-V9c` < 1,000, S1, within-3 table)
  - [x] `summaries.within_k_difference` (paired fraction within k edges, cluster bootstrap over held-out groups, unplaced/DNF = miss), unit-tested; `workflow/scripts/within_k_table.py` prints the close-out table
  - [x] Cluster runs S0 and S1 (2026-11-12; 156 jobs, `check_stage.py` PASS, 4.5 node-hours; archive `t28-final/`)
  - [x] Region rule applied from the S0 numbers: full-length, V4-150, V3-V4, V1-V2, V1-V3, V4-V5, V5-V6, V6-V8, `V7-V9c` (V7-V9 139, `V7-V9c` 2,626); frozen for T30
  - [x] Result (exploratory, `docs/runbook-t28.md`): all challengers non-inferior on V4-150 and the other amplicon regions (except bscampp V1-V2, lower bound -0.022); all not shown at full-length (bscampp -0.030, epa-ng-scampp and pplacer-scampp -0.023); no T30 extra challenger qualifies
- **Dependencies:** T22, T24, T31
- **Agent notes:** `c` regions apply to gg2 and gg2-wol (EMP has one region); `extract_regions` takes the dataset from the path, so no code differs. The oracle alignment is not planned for `c` regions. Backbone-independent windows: region queries are dataset-level, so the window comes from the queries' own aligned rows, not a backbone's.

### T31: WoL genome held-out set (`gg2-wol`) — closes #63
- **Week:** post-T24
- **Description:** A second held-out set on the same shipped GG2 reference whose queries are only WoL genome leaves (`^G\d{9}$`), for the T28 to T30 follow-up. Dataset key `gg2-wol` (`data/gg2-wol/{Bfull,B10k}`), never pooled with `gg2`; T22 stays as published; the T23/T24 figures and report filter `dataset == "gg2"`. Truth wording: "G-leaf genome position in GG2"; whether uDance kept the WoL2 topology fixed is UNVERIFIED; the apples2 caveat stays. Design: `design.md` sections 3, 4, 9; procedure: `docs/gg2.md`; cluster steps: `docs/runbook-t31.md`.
- **Construction (pre-registered):** seed 2026; N = 3,000 queries (2,000 if 6,000 <= G < 10,000; STOP below 6,000); clade pool = taxa of 25 to 2,000 leaves with >= 5 G members, pruned whole, up to 25 G members per clade as queries; singletons and >=99.9 seeds G only; default clade counts phylum 6, class 9, order 12, family 18, genus 18 (S0 sets the final values); B10k\* = uniform 10,000-leaf subsample of gg2-wol Bfull\*. Per-backbone ref-prep and hmmbuild run fresh.
- **S0 stop/go (fixed before any gg2-wol data):** G1 G >= 10,000 -> N 3,000; 6,000 to 9,999 -> N 2,000; below -> STOP. G2 one leaf per genome, else STOP. G3 STOP if P9 clade queries < 500 or G singletons outside clades < N minus clade queries. G4 STOP if V4-150 primer hits on G give < 2,000 queries at N. G5 a `c` region with < 30 primer-hit G rows is dropped. G6 highmem CPU models decide routing (`--partition` if all Xeon 6242, else `--nodelist`).
- **Deliverables:**
  - [x] `heldout.choose_groups` / `sample_queries`: `eligible`, `min_eligible` (filter only; `eligible=None` reproduces the T22 draw, regression test)
  - [x] `gg2.WOL_LEAF`, WoL constants, `wol_options`, `choose_seeded_groups(eligible=...)`; `build_gg2.py --wol`; `gg2_wol_build` rule (literal `data/gg2-wol` paths, own MANIFEST); dry-run DAG tests (own build, own ref-prep and hmmbuild; not in `config/smoke.yaml`)
  - [x] `workflow/scripts/probe_wol.py` + `src/phylobench/wol.py` (P1 to P10, G1 to G5 verdicts), tested on `tests/fixtures/tiny`
  - [x] `docs/runbook-t31.md`, `docs/gg2.md` WoL section, `design.md` sections 3/4/6/9
  - [x] S0 probe run by the user: GO on G1 to G6 (2026-11-06; 12,283 G leaves, N = 3,000, `WOL_RANKS` unchanged, highmem all Xeon 6242; `docs/runbook-t31.md`)
  - [x] The gg2-wol build, ref-prep and checksums on the cluster (2026-11-09; 3,000 queries, 0 non-G, 8 prep jobs ok, 0.1 node-hours; checksums and archive in `docs/gg2.md`)
- **Acceptance:** `pytest`, `ruff`, `snakemake --lint` and the smoke dry run pass; `eligible=None` regression test passes; a dry run of `data/gg2-wol/MANIFEST.tsv` plans `gg2_wol_build` and not `gg2_build`; the PR merges only after an S0 go.
- **Dependencies:** T22, T24
- **Agent notes:** Cost (T22-scaled, UNVERIFIED): build plus gg2-wol ref-prep and hmmbuild about 5 to 10 node-hours (Bfull FastTree used 196 GB in T22). Queries are G leaves: clades stay whole, so non-G clade members leave the backbone but are never queries.

### T24: Report and recommendation — closes #24
- [x] `results.md`: methods, verdict per (region, backbone) with effect sizes and CIs, per-bin descriptive tables (gg2 full-length and V4-150), cost tables (gg2, EMP 10k/100k), EMP concordance (labelled concordance), flagged licenses table from `LICENSES.md`; every claim cites a generated table
- [x] Tables are generated by `workflow/scripts/report_tables.py` from the checksum-verified `results/` tables (`src/phylobench/report.py`, pure and tested) and pasted between `<!-- table:key -->` markers; the header carries the regeneration command and the three sha256s
- [x] `tests/test_report.py`: unit tests on the sample tables plus a staleness test (checksums and table blocks vs `results/`), skipped with a reason when the real tables are absent (CI); run locally with `PHYLOBENCH_RESULTS`
- [x] Caveats: alpha=1.0, pruned Bfull\*, uDance/APPLES-2 truth bias and the sim10k cross-check (B10k\* only), DIPPER joint placement and zero-length contraction, hmmalign arm (oracle gap), short window, `mem_source`, hardware split, DNFs, B10k\*-only arms, small regions
- [x] Recommendation from accuracy, runtime and memory only: no arm passes the gate at Bfull\* (effect sizes, `sepp-pinned` as noise floor, no equivalence claim); B10k\* gate and cost ranking; GPU beside the CPU ranking; licenses flagged, not a factor
- [x] User sign-off (PR review, 2026-10-28)

### T23: Benchmark plots — closes #23
- [x] `tests/fixtures/sample_results/{runs,accuracy}.tsv` (about 240 KB, synthetic, schema-exact; gg2 + sim10k, 11 arms, apples2 convert DNFs, all-unplaced pplacer at Bfull\*, a timeout DNF, psutil and Xeon rows, GPU memory)
- [x] 10 PNGs: accuracy (edge distance, exact fraction, delta error) by similarity bin, backbone x region; verdict (paired difference vs sepp-prod, bootstrap 95% CI, pass margin 0.25, `unplaced`/`no-reference` states, sim10k cross-check); oracle-vs-hmmalign gap; runtime and peak memory vs similarity, backbone size and query count (log axes, DNF `x`, psutil hollow); end-to-end vs placement-only; GPU memory
- [x] `src/phylobench/summaries.py` (pure, tested; reused by T24) and `workflow/scripts/plot_{accuracy,cost}.py` driven only by `runs.tsv`/`accuracy.tsv`
- [x] Cost vs similarity uses each cell's median query similarity (captioned): runtime is measured per cell, not per bin
- [x] `snakemake plots -c 1` regenerates all figures from the sample TSVs in CI; real tables are plotted with the scripts directly (README)

### T22: Full benchmark execution — closes #22
- [x] `config/full.yaml` (304 cells; `exclude` key drops B10k\*-only arms, oracle and sim10k at Bfull\*, one capped pplacer Bfull\* cell) staged as S1 `full-b10k.yaml` (215 cells, `profiles/slurm-pilot`) and S2 `full-bfull.yaml` (89 cells, `profiles/slurm`); S3 collect with `full.yaml` alone; `check_stage.py` gates (#52)
- [x] Routing from measured memory: SEPP place rules on `highmem` (Intel Xeon Gold 6242, hardware caveat), every other place rule on whole `long` nodes (AMD EPYC 7302) (#54)
- [x] DIPPER adapter contracts zero-length backbone edges (CPU dipper-m scored at Bfull\*) (#53); pplacer `-nan`/`-inf` placements scored as unplaced (#55)
- [x] sim10k panel: 11 arms x {full-length, V4-150}, hmmalign, B10k\* only; T17-lite skipped (user decision)
- [x] Acceptance (`check_stage.py config/full.yaml`, 2026-10-28): coverage, mem_source, cpu_ratio, threads, gpu PASS; 839 `runs.tsv` rows over 304 cells; no OOM or timeout DNFs
- [x] DNFs (all `convert`, data not failures): 29 apples2 `guppy tog` (allow-listed); 1 pplacer at gg2/Bfull\*/V4-150 (`guppy tog` cannot lex `-nan`). That pplacer cell placed ok in 2.6 h / 74 GB but its likelihoods underflowed: 0 of 879 queries scored
- [x] Node-hours: P0 0.44, S1 8.13, S2 51.04 (highmem 22.41, long 28.03, gpu 0.51, short 0.09), S3 local; total about 60 against a 580 ceiling
- [x] Archive at git `8fb2ab8`: `/ddn_scratch/lxxu/phylobench-archive/t22-final.tgz` (958 MB, 3,252 entries, sha256 `234bbbba27ab0b3d609e6690d24a95a4eb0acc31985ce7686a7ec4016128cb37`); tables in `t22-final/` with `SHA256SUMS`, copied to laptop `results/` and verified

### T21: HPC profile and pilot — closes #21
- [x] `profiles/slurm/config.yaml`: one rule per sbatch (cgroup `memory.peak` primary), retries 0, 16 cpus/task, `--exclusive` place rules on `long` (72 h), shared prep/convert, DIPPER GPU on `gpu` / `b-gpu-21` (RTX 3090, `gpu: 1`, 196608 MB under `MaxMemPerCPU`); `profiles/slurm-pilot` moves `long` rules to `short` (higher PriorityTier); executor plugins 2.8.0 / jobstep 0.6.1 pinned; harness `timeout_s` 71 h
- [x] Pilot at B10k\*: all 33 cells (11 arms x gg2 full-length, gg2 V4-150, emp-10k V4-150) `ok`, 3 repeats on gg2 V4-150 for timing CV, plus a Bfull\* `dipper-m-gpu` probe (GPU 780 MB); about 2.1 node-hours
- [x] `docs/pilot.md`: per-arm runtime/memory, timing CV, pre-registered Bfull\* go/no-go with T22 recommendation (keep all arms, `highmem` for memory-flagged full-length cells), findings (apples2 `guppy tog` DNF, pplacer `cpu_s` undercount, env-provenance metadata cleanup)

### T27: Day-0 cluster capability check — closes #27
- [x] `docs/cluster.md`: Barnacle nodes (GPU node `b-gpu-23`: 2× Xeon Silver 4110, 16 CPUs, 93 GiB, kernel 6.12 EL10), account `knightlab`, partitions and wall limits, scratch `/ddn_scratch/$USER` (no quota)
- [x] cgroup v2 `memory.peak` readable from a job step → `mem_source=cgroup` primary
- [x] Apptainer 1.5.0, driver 580.126.20 / CUDA 13.0; RTX 3090 on `b-gpu-21`/`-22`, Tesla V100 32 GB on `b-gpu-23`/`-24` (probed); pinned DIPPER image runs a fixture `--add` with `--nv` on both cards (no `-T` in the GPU build)
- [x] `snakemake-executor-plugin-slurm` 2.8.0 (+ jobstep 0.6.1) resolves against Snakemake 9.27.0; pinning is T21
- [x] Memory sections of `deployer.md` / `diagnostics.md`

### T18: GG2 16S dataset — closes #18
- [x] Checksummed download via `workflow/scripts/fetch.sh` (shared with T19); both `.qza` sha256 pinned in `workflow/rules/gg2.smk`; `.qza` unzipped with stdlib `zipfile` (`unzip_qza.py`)
- [x] Bfull\* = shipped minus held-out minus exact duplicate rows (0 on GG2 2022.10); B10k\* = seeded uniform subsample; `check_backbone` enforces bifurcation, no held-out leaf, no duplicates (`src/phylobench/gg2.py`)
- [x] 1,000 held-out queries × 9 regions; ≥99.9 seeding by replacement; `data/gg2/MANIFEST.tsv` (`kind backbone region bin path n sha256 flagged`), bins < 100 flagged; L = 1,598, R = 331,269 (`docs/gg2.md`)
- [x] `accuracy.true_positions` accepts extra non-backbone reference leaves (primer exclusions)
- [ ] Full build on HPC (user-confirmed): `snakemake --use-conda -c 16 data/gg2/MANIFEST.tsv`

### T19: EMP V4 ASV query sets — closes #19
- [x] Checksummed BIOM download (`emp_download` via T18's `fetch.sh`; sha256 pinned on first download, none published); all 197,711 observation IDs verified unique 150-bp ACGT
- [x] Nested `emp-10k` / `emp-100k` query sets (seed 0), region `V4-150`, `alns: [hmmalign]`; `sim` per ASV vs each backbone; `data/emp/MANIFEST.tsv` (T18 columns + `dataset`)
- [x] Concordance = edge distance to the `sepp-prod` placement on the same backbone (`phylobench.concordance`, `concordance` rule) into `results/concordance.tsv`, `label=concordance`; `accuracy.tsv` carries accuracy only
- [x] EMP links GG2's backbone, ref-prep and HMM (one per backbone); `config/emp.yaml`; `docs/datasets/emp.md`; `h5py` added to `envs/phylobench.yaml`

### T12: bscampp family + EPA-ng control — closes #12
- [x] Wrapper DoD for `pplacer-scampp`, `epa-ng-scampp`, `bscampp`, `epa-ng`: `workflow/rules/{bscampp,epa-ng}.smk`, `config/arms/*.yaml`, `docs/tools/{bscampp,epa-ng}.md`
- [x] External pinned `pplacer`/`epa-ng`, per-env config from `envs/bscampp.post-deploy.sh`; rules check `place.log` for the env config paths and fail if `~/.bscampp` is initialized
- [x] `bscampp`: `--threads {threads} --cpus-per-job 2`, subtree 2000, votes 5 explicit
- [x] `epa-ng` control is B10k\*-only by design; not expressible in arm config, so T22 drops it at Bfull\*

### T10: pplacer + sepp-pinned wrappers — closes #10
- [x] `pplacer` arm at Wrapper DoD (`-j {threads}`, shipped `raxml-info.txt`); harness `--timeout 86400` on every pplacer cell (deviation from design.md §5: global, not Bfull\*-only)
- [x] `sepp-pinned` arm (required: QIIME 2 2026.7 ships pplacer alpha19, pin is alpha23): `workflow/rules/sepp-pinned.smk`, `config/arms/sepp-pinned.yaml` — `run_sepp.py -A 1000 -P 5000 -x {threads}`, cell-local `-d`/`-p`, unaligned queries, phases `align+place` + shared `convert`; `smoke_min_exact` to be set once CI reports it
- [x] Capped Bfull\* overlay `config/pplacer-bfull-cap.yaml` (placeholder dataset `gg2-v4-1k`, produced by T16/T21 data prep)
- [x] SEPP's jplace v1 normalized to v3 by T26's `sepp_jplace.py` (`phylobench.jplace.from_sepp`) after an ok run
- [x] Provenance: identical pplacer url#md5 lock line across pplacer/sepp/bscampp locks, enforced by `envs.yml` lock-guard; `env_lock_sha256` on every row
- [x] `docs/tools/pplacer.md`, `docs/tools/sepp-pinned.md`; `LICENSES.md` unchanged

### T26: sepp-prod wrapper (production baseline) — closes #26
- [x] Run SEPP standalone with production's command and versions (QIIME 2 2026.7's sepp/pplacer/hmmer) on the GG2 reference, outside QIIME 2 — the yardstick for every verdict.
- [x] Wrapper DoD (env = `envs/sepp-prod.yaml`: sepp 4.5.6, pplacer 1.1.alpha19, hmmer 3.4, openjdk 25.0.2 as shipped in QIIME 2 2026.7, own lockfile; no QIIME 2)
- [x] `run-sepp.sh <q> <name> -x {threads} -A 1000 -P 5000 -a -t -r` directly, per-job working dir and temp dir; single phase `align+place+convert`
- [x] SEPP's jplace (v1, `[N]` edges) normalized to v3 and scored by the shared `evaluate` rule
- Scope change 2026-10-19 (user): no q2-fragment-insertion, no QIIME 2 env, no q2-vs-direct equality check.
- Files: `workflow/rules/sepp-prod.smk`, `config/arms/sepp-prod.yaml`, `envs/sepp-prod.yaml`, `phylobench.jplace.from_sepp`, `docs/tools/sepp.md`

### T15: DIPPER wrapper — closes #15
- [x] Arms `dipper-m` (CPU, `-i m -d 2 -T`), `dipper-r` (raw `-i r -T`, B10k\* only via run config), `dipper-m-gpu` (Apptainer `--nv`, harness `--gpu`, image pinned by digest; manual tier, verified on the cluster in T27)
- [x] `workflow/rules/dipper.smk` → T25 adapter (`dipper_to_jplace.py`, fail-loud RF check) → T5 evaluate; CPU arms green in the CI smoke matrix
- [x] `docs/tools/dipper.md`, `LICENSES.md`; CI smoke glob skips `*-gpu` arms

### T8: Tiny end-to-end smoke test — closes #8
- [x] `config/smoke.yaml`, `config/arms/pplacer.yaml`, `workflow/rules/{pplacer,evaluate,smoke}.smk`; `phylobench.tables` + `check_smoke.py`
- [x] `results/runs.tsv` (design §6 columns + `run_id`, `dnf_reason`, `env_lock_sha256`; non-ok → `status=DNF`) and `results/accuracy.tsv`
- [x] CI `arms` → `smoke-arm` matrix (one job per `config/arms/*.yaml`) → `smoke` aggregate; asserts backbone-width aligned queries, forced-DNF row, ok + provenance on every other row, no conda pin-file fallback
- [x] Arm contract for wrappers: `docs/harness.md` §7; `docs/tools/pplacer.md`; guppy layout `{cell}/placements.tog.*`

### T14: APPLES-2 wrapper — closes #14
- [x] `workflow/rules/apples.smk` (`apples2_place`, `run_apples.py -D` on the T6 `me-tree.nwk`, no per-job FastTree), `config/arms/apples2.yaml`
- [x] `docs/tools/apples.md`: output numbering, uDance-bias caveat, known unplaceable-query issue (T22)

### T7: Regions and query alignment — merged in #41 (2026-10-16)
`phylobench.regions` (IUPAC primer matching for V4-150, V3-V4, V1-V2, V1-V3, V4-V5, V5-V6, V6-V8, V7-V9 with exclusion counts) and `workflow/rules/align.smk` (backbone `hmmbuild` + `hmmalign`, masked to backbone columns, timed `align` phase, oracle passthrough for B10k\*). Notes in `docs/tools/hmmer.md`.

### T16: Similarity, held-out construction, and simulated cross-check — merged in #39 (2026-10-16)
`phylobench.similarity` (windowed exact-integer sim, bins, per-bin report), `phylobench.heldout` (monophyletic-taxon clade/singleton selection, tree/alignment pruning), `workflow/scripts/make_sim_panel.py` (10k-leaf simulated panel to `data/sim10k`). ≥99.9 seeding moved to T18 (needs Bfull* similarity). 10k × 10k × 1500 similarity ≈ 5 s.

### T25: Tree <-> placement conversion (guppy tog + DIPPER adapter)
- [x] `workflow/rules/convert.smk`: `guppy tog` rule, harness-wrapped (phase `convert`)
- [x] `phylobench.dipper_adapter`: XOR edge signatures, one postorder pass, topology check fails loudly; reuses T5 `true_positions`
- [x] `guppy-tog` CI workflow (`convert.yml`, not required); adapter perf test on 100k queries / 330k leaves < 60 s
- [x] `docs/tools/dipper.md`, `docs/tools/guppy.md`; design.md 1.3 rooting-agnostic

### T2: License and install audit — merged in #33 (2026-10-15)
Pinned envs + linux-64 lockfiles for 8 tools and QIIME 2 2026.7, `envs.yml` CI (lock-guard + 9 installs, not required), `LICENSES.md` (flags only), `docs/audit.md`. pplacer pinned at 1.1.alpha23; QIIME 2 2026.7 ships alpha19 → `sepp-pinned` required. BSCAMPP uses an immutable per-env config.

### T3: Tiny fixture dataset — merged in #31 (2026-10-15)
Platform-deterministic simulator (`phylobench.simulate`), 100-leaf backbone + 10 held-out queries in `tests/fixtures/tiny/`, byte-identical on macOS and Linux.

### T4: Measurement harness — merged in #32, test fix #35 (2026-10-15)
`phylobench-measure` / `python -m phylobench.measure`; DNF and invocation contract in `docs/harness.md`. Linux `ru_maxrss` is inherited across fork/exec — never call `run()` in-process from a large parent.

### T5: Accuracy metrics library — merged in #34 (2026-10-15)
`phylobench.jplace` + `phylobench.accuracy`: bipartition-keyed truth, polytomy-aware edge distance, delta error, public `edge_distance` core for T19, hashing helpers for T25. 331k-leaf scoring ≈ 17 s.

### T1: Repo skeleton and CI — merged in #29 (2026-10-15)
Skeleton, `config/schema.yaml`, `envs/phylobench.yaml`, CI job `lint-test` (now a required check on `main`). Pin change: pandas 2.3.3 (bioconda snakemake 9.27.0 requires pandas <3).

### T6: Reference prep (pruning + model conversion) — merged 2026-10-16
`phylobench.models` (RAxML-8 info to `GTR{..}+FU{..}+G4m{1.0}`, strict `ac ag at cg ct gt` label check, alpha as shipped), `refprep.smk` (model writer + harness-wrapped FastTreeMP `-nome -noml` ME tree, phase `ref-prep`), `envs/raxml-ng.yaml` 2.0.3 + lock. `envs.yml` T6 steps: raxml-ng `--check`, epa-ng and pplacer on the fixture, FastTreeMP run. No pruning (T16/T18).
