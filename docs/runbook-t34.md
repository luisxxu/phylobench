# T34 runbook: amplicon held-out test on `gg2-mj`

Stages S0 (read-only probe, before the T34 PR merges), S1 (build, ref-prep, checksum), S2 (the 5-cell run on `highmem`, tables, archive). Same conventions as `docs/runbook-t30.md` and `docs/runbook-t31.md`: run from `barnacle-login`, in `/ddn_scratch/lxxu/phylobench`, `phylobench` env active, inside `tmux`, SLURM account `knightlab`, archive directory `/ddn_scratch/lxxu/phylobench-archive`. One command per block; after each step, paste back what the "Paste" line says. Targets come before `--configfile`; the user runs everything, agents never touch the cluster. Never run two `snakemake` invocations in the same working directory. Hand-typed `srun` always carries `-n 1`. Cluster facts: `docs/cluster.md`.

What T34 asks: is `bscampp` as accurate as production SEPP on `MJ*` UMI amplicon queries at V4-150 (Bfull\*, 16 threads, Xeon Gold 6242)? The set, its truth wording and the paper passage behind it: `docs/gg2.md` ("MJ amplicon held-out set (T34)"). Rule, power and outcome mapping: `TICKETS.md` T34, `design.md` sections 3 and 9. The only placeholders in this file are `<T34_PR_SHA>` and `<T34_MERGE_SHA>`.

## Pre-registered rules (frozen in the PR, before any gg2-mj data)

- **Primary:** `hmmalign/bscampp` minus `raw/sepp-prod` at **V4-150**: paired difference in the fraction of queries within 3 edges; cluster bootstrap over held-out groups (a clade is one cluster, a singleton its own), B = 10,000, seed 0; an unplaced or DNF challenger query is a miss; a DNF reference makes it undecidable. **Non-inferior** iff the one-sided 95% lower bound is above -0.02. Headline "as accurate as production SEPP on amplicon queries at V4-150" iff non-inferior; else "not shown" or "undecidable". The wording states the query mix (up to about 16% clade queries, the rest singleton MJ leaves) and the truth caveat.
- **Secondary, equal prominence:** the same statistic at full-length. **Control:** `raw/sepp-pinned` minus `raw/sepp-prod` at V4-150.
- **Descriptive (no verdict):** mean edge-distance difference with its CI, the 0.25-edge gate (undecidable), the G-only skeleton exact-edge difference (k = 0), per-bin tables (bins under 100 flagged, never pooled across backbone sizes), cost.
- **Truth wording:** "MJ-leaf 16S position in GG2 (uDance)". Not independent of 16S signal (the paper passage in `docs/gg2.md` is UNVERIFIED until read). GG2 truth was seeded by uDance, which used APPLES-2: always carry the apples2 caveat.
- V4-150 was chosen as the primary after T33 (exploratory), on use-case grounds; not blind.
- No interim looks, no reruns. OOM or timeout is a DNF row. **Cost stop: 80 node-hours** (`sacct`). Estimate 17 to 20, UNVERIFIED.
- Power (UNVERIFIED arithmetic; no gate): at N = 10,000 and V4-150, 0.65 to 0.99 if the true difference is 0 (variance split 0.94), 0.41 to 0.86 at -0.006; at full-length about 0.01 if T33's -0.025 is real, so "not shown" there is an expected outcome and is reported as such (`TICKETS.md` T34).

## S0 stop/go gates

| Rule | Read from | Decision |
|---|---|---|
| T0 | archive read, no compute | Informational, never decides: `apples2` mj-amplicon rows of the T33 source split. A good apples2 number is a prompt to ask the user, not a verdict |
| G1 | P1-P3 (MJ leaves) | MJ >= 100,000: N = 10,000. 60,000 to 99,999: N = 6,000. Below 60,000: STOP |
| G2 | P1-P3 (label shapes, no-lineage count) | A person reads the top MJ label shapes, the labels containing `MJ` but not starting with it, and the count per `MJ\d+` prefix. STOP if one record is split into copies. Printed `REVIEW` if MJ leaves without a lineage exceed 1% (a dashed label has no taxonomy key) |
| G3 | P9 | STOP if the draw fails, `singletons_ok` is false, or clade queries < 200 (each drawn clade gives at least 5). A per-rank shortfall in P6 changes `MJ_RANKS` in the PR |
| G4 | P8 | V4-150 primer-matched (515F and 806R both present) on >= 80% of MJ rows, else STOP and ask the user; no column-window fallback |
| G5 | `sinfo`, `lscpu` | All highmem nodes Xeon Gold 6242, else pin the node (`--nodelist`) |

`probe_wol.py --source mj` prints G1 to G4 from the numbers; G5 is read from `lscpu`. The PR does not merge before the user's GO.

## Matrix

| Item | Value |
|---|---|
| Config | `config/t34.yaml` |
| Profile | `profiles/slurm-highmem` (S2), `profiles/slurm` (S1) |
| Dataset, backbone | `gg2-mj`, `Bfull` only |
| Regions | `full-length`, `V4-150` |
| Cells (5) | `raw/sepp-prod` x {`full-length`, `V4-150`} (reference), `hmmalign/bscampp` x {`full-length`, `V4-150`}, `raw/sepp-pinned` x {`V4-150`} |
| Not run | every COST arm, `pplacer`, `epa-ng`, `dipper-*`, `apples2`, every other region, B10k\* |
| Threads | 16 per job, SLURM and tool flag |

Nothing is reused or rerun: no cell of this config has an earlier run_id (`tests/test_t34_config.py`).

## Expected jobs in the dry runs

S1 build (target `data/gg2-mj/MANIFEST.tsv`): **1 job**, `gg2_mj_build` (16 cpu, 32 GB); none for `gg2_build`, `gg2_wol_build`, `gg2_download`, `gg2_unzip`.

S1 prep (three targets, Bfull only): **4 jobs**, one each of `refprep_me_tree`, `refprep_epa_ng_model`, `backbone_stockholm`, `hmmbuild`. `collect_tables` needs the me-tree run record, so the FastTree job runs here as it did in T31.

S2 (`all`, after S1): **24 jobs**.

| Rule | Jobs |
|---|---|
| `extract_regions`, `hmmalign`, `mask_hmmalign`, `similarity` | 2 each |
| `sepp_prod`, `bscampp_place` | 2 each |
| `sepp_pinned_place` | 1 |
| `guppy_tog` | 3 (`sepp-pinned` 1, `bscampp` 2; `sepp-prod` writes its jplace directly) |
| `evaluate` | 5 |
| `run_specs`, `collect_tables`, `all` | 1 each |

Absent in S2 (a STOP if any appears): `gg2_unzip`, `gg2_mj_build`, `gg2_build`, `gg2_wol_build`, `backbone_stockholm`, `hmmbuild`, `refprep_*`, `upp_*`, `oracle_region`, `pplacer_place`, `epa_ng_place`, `dipper_*`, `pplacer_scampp_place`, `epa_ng_scampp_place`, `bscampp_b5000_place`, `apples2_place`, and anything for B10k, `gg2` or `gg2-wol`.

Greps on the S2 dry-run log: `slurm_partition=highmem` 10, `tasks=1` 10, `--exclusive` 5.

## Cost estimate (UNVERIFIED)

Scaled linearly from T30 Table 25 and T22: `sepp-prod` full-length about 2.9 s per query plus about 650 s fixed gives 7.7 to 10.2 h at 10,000 queries; V4-150 (1,917 s for 2,703 queries) about 1.8 h at about 9,230; `sepp-pinned` V4-150 about 1.8 h; `bscampp` about 2 h at full-length and 0.7 h at V4-150; build under 1; prep about 0.3; `hmmalign`, `guppy_tog`, `similarity`, `evaluate` about 2 to 3. Total about 17 to 20 node-hours (T30: 23.2 for 37 cells). SEPP peak memory is flat in the number of queries (277 GB at 1,000, 280 GB at 3,000): expect about 280 to 300 GB at 10,000, under the 1.5 TB request; UNVERIFIED at 10,000. Only two highmem nodes (`b-cn-25`, `b-cn-26`): the exclusive SEPP jobs run two at a time and the 8 to 10 h full-length `sepp-prod` job dominates the wall time (about 12 to 20 h). Stop: 80 node-hours.

## S0: probe (read-only, no benchmark jobs)

```bash
tmux new -s t34
```

Paste: nothing.

```bash
cd /ddn_scratch/lxxu/phylobench && conda activate phylobench
```

Paste: nothing.

```bash
git fetch origin && git status --short
```

Paste: the output (expect empty).

```bash
git checkout --detach <T34_PR_SHA>
```

Paste: the last line.

```bash
git rev-parse HEAD
```

Paste: the SHA.

```bash
python -m pytest -q tests/test_wol.py tests/test_gg2.py tests/test_t34_config.py tests/test_decision_table.py
```

Paste: the last line.

T0 (informational, no compute):

```bash
grep -i "apples2" /ddn_scratch/lxxu/phylobench-archive/t33-final/source-split.txt | grep -i "mj-amplicon"
```

Paste: the output.

```bash
mkdir -p logs
```

Paste: nothing.

The probe holds the 331k-row alignment (about 0.5 GB) and a 16 * R * L byte similarity table (about 8.5 GB); 96 GB is generous.

```bash
srun -A knightlab -p short -n 1 -c 8 --mem=96G -t 04:00:00 python workflow/scripts/probe_wol.py --source mj --reference-dir data/gg2/shipped/sepp-reference --taxonomy data/gg2/shipped/tax/taxonomy.tsv --backbone-dirs data/gg2/Bfull 2>&1 | tee logs/t34-s0-probe.txt
```

Paste: the full output (P1 to P10 and the G1 to G4 verdict lines).

```bash
sinfo -p highmem -N -o "%N %T %m %c"
```

Paste: the output.

```bash
for n in $(sinfo -p highmem -N -h -o "%N" | sort -u); do echo "$n: $(srun -A knightlab -p highmem -w $n -n 1 -t 5 lscpu | grep 'Model name')"; done
```

Paste: the output (one line per node). G5: if every node is a Xeon 6242, route by partition.

Stop here and wait for the user's go or stop on T0 and G1 to G5. No build before that, and the PR does not merge before a go. The S0 table below is filled in from the paste-back before merge.

### S0 result

User ran on Barnacle at `741203d` (2026-12-02); targeted tests 63 passed. User's decision: **GO, truth labelling (A) stands** ("GO, (A) stands"). Verdicts: **G1 to G4 GO**; G5 GO from the T30 preflight (2026-11-24: `highmem` = `b-cn-25`, `b-cn-26`, both Intel Xeon Gold 6242).

| Check | Result |
|---|---|
| P1-P3 | 331,269 leaves, 240,844 `MJ*`: `MJ#_#_barcode#_umi#bins_ubs_#` 234,040, `MJ#_barcode#_umi#bins_ubs_#` 6,803, `MJAT#` 1 (a non-amplicon label that `query_source` also counts; at most one query, kept as pre-registered). Prefixes MJ005 to MJ034 (6,803 to 37,082 each). Labels with `MJ` inside but not as prefix are GenBank accessions, correctly excluded. 0 MJ leaves without lineage |
| G1 | 240,844 >= 100,000: N = 10,000 |
| G2 | GO: no record split into copies (each label carries its own UMI bin); 0.00% without lineage |
| P4, P5 | 238,562 MJ leaves in the T22 Bfull\*; lineage depth mostly 6 to 7 |
| P6 | clades with capacity: rank 1 42, 2 107, 3 262, 4 521, 5 1,161 (no shortfall at 6/9/12/18/18) |
| G3 | GO: 63 clades, 1,472 clade queries (14.7% of N), 8,528 singletons wanted, 230,598 eligible outside clades |
| P7 | MJ ungapped length median 1,495 (q10 1,468, q90 1,518, min 991) |
| G4 | GO: V4-150 primer-matched on 96.9% of MJ rows (233,388 ok, 2,369 no forward, 5,087 no reverse) |
| P10 | 1,133 of 2,000 sampled MJ leaves have a >= 99.9% neighbour: most singleton queries keep a near-identical backbone relative (the stated query mix) |
| T0 | informational: `apples2` on T22 `mj-amplicon`, Bfull\* V4-150 +4.35 [+2.40, +6.63] edges, within-3 -0.034 (lower -0.097); no prompt |

## S1: build and ref-prep (after the PR merged and S0 said go)

```bash
git fetch origin && git checkout --detach <T34_MERGE_SHA> && git rev-parse HEAD
```

Paste: the SHA.

```bash
snakemake data/gg2-mj/MANIFEST.tsv -n --profile profiles/slurm --configfile config/t34.yaml > logs/t34-build-dryrun.txt 2>&1
```

Paste: nothing.

```bash
grep -A8 "^Job stats" logs/t34-build-dryrun.txt
```

Paste: the output. STOP unless it is exactly one job, `gg2_mj_build`.

```bash
snakemake data/gg2-mj/MANIFEST.tsv --profile profiles/slurm --configfile config/t34.yaml 2>&1 | tee logs/t34-build.log
```

Paste: the last 15 lines. Expected wall: under an hour (the query count only scales the matmul time; memory is bound by the reference table).

```bash
tail -n 12 logs/gg2-mj/build.log
```

Paste: the output (held-out leaf count, queries, seeded, duplicates removed, per-region bin lines, any `WARNING`).

```bash
python -c "
import pandas as pd
h = pd.read_csv('data/gg2-mj/heldout.tsv', sep='\t')
q = h[h['query'] == 1]
print(len(q), 'queries;', q['group_type'].value_counts().to_dict())
print('non-MJ queries:', (~q['leaf'].str.startswith('MJ')).sum())
print('clades:', h[h.group_type == 'clade'].groupby('rank')['group'].nunique().to_dict())
print('seeded:', int(h['seeded'].sum()))
old = pd.read_csv('data/gg2/heldout.tsv', sep='\t')
print('queries also T22 queries:', len(set(q['leaf']) & set(old[old['query'] == 1]['leaf'])))
"
```

Paste: the output. `non-MJ queries` must be 0 (STOP otherwise); the T22 overlap is reported, not excluded.

```bash
awk -F'\t' '$1=="bin" && ($3=="full-length" || $3=="V4-150") {print $2, $3, $4, $6, $8}' data/gg2-mj/MANIFEST.tsv
```

Paste: the output (bin counts per backbone; flagged bins are data). Only the Bfull rows are used.

Prep dry run (Bfull only, no B10k):

```bash
snakemake results/ref-prep/gg2-mj/Bfull/me-tree.nwk results/ref-prep/gg2-mj/Bfull/epa-ng.model results/gg2-mj/Bfull/align/backbone.hmm -n --profile profiles/slurm --configfile config/t34.yaml > logs/t34-prep-dryrun.txt 2>&1
```

Paste: nothing.

```bash
grep -A10 "^Job stats" logs/t34-prep-dryrun.txt
```

Paste: the output. STOP unless the total is 4 (`refprep_me_tree`, `refprep_epa_ng_model`, `backbone_stockholm`, `hmmbuild`, one each) and there is no `gg2_*`.

Wait for the user's confirmation, then record the start time.

```bash
date +%Y-%m-%dT%H:%M:%S > logs/t34-prep.start
```

Paste: nothing.

```bash
snakemake results/ref-prep/gg2-mj/Bfull/me-tree.nwk results/ref-prep/gg2-mj/Bfull/epa-ng.model results/gg2-mj/Bfull/align/backbone.hmm --profile profiles/slurm --jobs 4 --keep-going --configfile config/t34.yaml 2>&1 | tee logs/t34-prep.log
```

Paste: the last 30 lines.

```bash
grep -c "Error in rule" logs/t34-prep.log; grep -h '"status"' results/ref-prep/gg2-mj/Bfull/me-tree.run.json results/gg2-mj/Bfull/align/hmmbuild.run.json
```

Paste: the output (expect 0 errors and two `"status": "ok"`; STOP if hmmbuild is not ok).

```bash
sacct -X -n -P -u lxxu -A knightlab -S "$(cat logs/t34-prep.start)" --format=Elapsed,NNodes | awk -F'|' '{n=split($1,d,"-"); days=(n==2)?d[1]:0; t=(n==2)?d[2]:d[1]; split(t,h,":"); s+=(days*24+h[1]+h[2]/60+h[3]/3600)*$2} END{printf "%.1f node-hours\n", s}'
```

Paste: the number (estimate about 0.3 for prep, UNVERIFIED).

Checksums and archive:

```bash
sha256sum data/gg2-mj/MANIFEST.tsv data/gg2-mj/heldout.tsv data/gg2-mj/queries.fasta data/gg2-mj/Bfull/tree.nwk
```

Paste: the output (recorded in `docs/gg2.md` by PR2).

```bash
tar czf /ddn_scratch/lxxu/phylobench-archive/t34-gg2-mj.tgz data/gg2-mj logs/t34-*.txt logs/t34-*.log logs/gg2-mj && ls -l /ddn_scratch/lxxu/phylobench-archive/t34-gg2-mj.tgz
```

Paste: the output.

## S2: preflight

Checks that nothing in the pipeline code changed since S1 and that the T30 tables are archived (`collect_tables` rewrites `results/{runs,accuracy,concordance}.tsv` with the planned cells only).

```bash
git rev-parse HEAD && git status --short
```

Paste: the SHA and the (empty) status.

```bash
python -c "import phylobench, snakemake; print(phylobench.__file__, snakemake.__version__)"; conda list -n phylobench "snakemake-executor-plugin-slurm*" | grep slurm
```

Paste: the output (expect a path under `/ddn_scratch/lxxu/phylobench/src`, `9.27.0`, plugin `2.8.0`, jobstep `0.6.1`).

```bash
python -m pytest -q tests/test_t34_config.py tests/test_profile.py tests/test_decision_table.py tests/test_summaries.py tests/test_within_k.py tests/test_skeleton.py tests/test_skeleton_table.py
```

Paste: the last line.

```bash
test -s /ddn_scratch/lxxu/phylobench-archive/t30-final/accuracy.tsv && test -s /ddn_scratch/lxxu/phylobench-archive/t30-final/runs.tsv && echo "t30-final present" || echo "STOP: t30-final missing from the archive; do not continue"
```

Paste: the output. On `STOP`, do not continue.

```bash
sha256sum results/runs.tsv results/accuracy.tsv results/concordance.tsv; cat /ddn_scratch/lxxu/phylobench-archive/t30-final/SHA256SUMS
```

Paste: the output. If the three `results/` checksums equal the `SHA256SUMS` lines, no copy is needed; otherwise:

```bash
for t in runs accuracy concordance; do cp results/$t.tsv /ddn_scratch/lxxu/phylobench-archive/$t-pre-t34.tsv; done; sha256sum /ddn_scratch/lxxu/phylobench-archive/*-pre-t34.tsv
```

Paste: the output (or "no copy needed").

```bash
sinfo -p highmem -o "%P %N %c %m %t"; for n in b-cn-25 b-cn-26; do srun -A knightlab -p highmem -w $n -n 1 -c 1 --mem=1G -t 00:05:00 lscpu | grep "Model name"; done; squeue -p highmem -h | wc -l; sbatch --test-only -A knightlab -p highmem --exclusive --ntasks=1 --mem=1500000 -t 4320 --wrap "true"
```

Paste: the output (expect `b-cn-25` and `b-cn-26`, 64 CPUs, 1546528 MB, Intel Xeon Gold 6242 twice, a queue length, and a start-time estimate with no error).

## S2: dry run

```bash
snakemake all -n --profile profiles/slurm-highmem --configfile config/t34.yaml > logs/t34-dryrun.txt 2>&1
```

Paste: nothing.

```bash
grep -A30 "^Job stats" logs/t34-dryrun.txt | head -34
```

Paste: the output. STOP unless the total is 24 and every rule count matches "Expected jobs in the dry runs"; STOP if any absent rule appears.

```bash
grep -c "slurm_partition=highmem" logs/t34-dryrun.txt; grep -c "tasks=1\(,\|$\)" logs/t34-dryrun.txt; grep -c -- "--exclusive" logs/t34-dryrun.txt
```

Paste: the three numbers (expect 10, 10, 5).

```bash
snakemake all --list-changes code --profile profiles/slurm-highmem --configfile config/t34.yaml; echo "--- params"; snakemake all --list-changes params --profile profiles/slurm-highmem --configfile config/t34.yaml; echo "--- input"; snakemake all --list-changes input --profile profiles/slurm-highmem --configfile config/t34.yaml
```

Paste: the output. Expect `code` empty, `params` only `run_specs`, `input` only `collect_tables`; anything else is a STOP (finished prep would rerun).

Wait for the user's confirmation before the run.

## S2: run

```bash
date +%Y-%m-%dT%H:%M:%S > logs/t34.start
```

Paste: nothing.

```bash
snakemake all --profile profiles/slurm-highmem --jobs 6 --keep-going --configfile config/t34.yaml 2>&1 | tee logs/t34.log
```

Paste: nothing until it ends; then the last 30 lines of `logs/t34.log`.

Once a day from a second window: steps with NTasks other than 1 (`-S` is required; job rows have empty NTasks). **STOP and `scancel` the stage if any NTasks is not 1.**

```bash
sacct -P -r highmem -u lxxu -A knightlab -S "$(cat logs/t34.start)" --format=JobID,NTasks,AllocCPUS,NodeList | awk -F'|' 'NR==1{print; next} $1 ~ /\.[0-9]+$/ {n++; if ($2!=1) bad++} END{print n+0, "srun steps;", bad+0, "NTasks != 1"}'
```

Paste: the last line.

```bash
sacct -X -n -P -u lxxu -A knightlab -S "$(cat logs/t34.start)" --format=Elapsed,NNodes | awk -F'|' '{n=split($1,d,"-"); days=(n==2)?d[1]:0; t=(n==2)?d[2]:d[1]; split(t,h,":"); s+=(days*24+h[1]+h[2]/60+h[3]/3600)*$2} END{printf "%.1f node-hours\n", s}'
```

Paste: the number. **STOP and `scancel` the stage above 80.**

## After the run

```bash
grep -c "Error in rule" logs/t34.log
```

Paste: the number, and the matching lines if it is not 0. Two-failure rule: if two jobs of one class `(rule, backbone)` fail, stop and paste; do not rerun. A SEPP timeout or OOM is a DNF row (data), not a failure.

```bash
python workflow/scripts/check_stage.py config/t34.yaml
```

Paste: the full output. `FAIL` lines block the stage; `INFO` lines are OOM or timeout DNFs.

The NTasks command above over the finished stage (expect at most 10 `srun` steps, 0 bad, nodes `b-cn-25` and `b-cn-26`). **STOP if any NTasks is not 1 or a step ran elsewhere.**

```bash
sacct -P -r highmem -u lxxu -A knightlab -S "$(cat logs/t34.start)" --format=JobID,NTasks,AllocCPUS,NodeList | awk -F'|' 'NR==1{print; next} $1 ~ /\.[0-9]+$/ {n++; if ($2!=1) bad++} END{print n+0, "srun steps;", bad+0, "NTasks != 1"}'
```

Paste: the full output.

`cpu_model` check (`check_stage.py` does not look at it). Expect 10 rows: 2 `hmmalign` + 5 place-class + 3 `convert`; the `hmmbuild` row has no region and ran on another partition.

```bash
python - <<'EOF'
import pandas as pd
runs = pd.read_csv("results/runs.tsv", sep="\t")
phases = ["align", "place", "convert", "align+place", "align+place+convert"]
rows = runs[(runs["dataset"] == "gg2-mj") & (runs["backbone"] == "Bfull") & runs["region"].notna() & runs["phase"].isin(phases)]
print(len(rows), "rows (expect 10)")
print(rows.groupby(["cpu_model", "threads"], dropna=False).size())
bad = rows[~rows["cpu_model"].fillna("").str.contains("Xeon.*Gold 6242") | (rows["threads"] != 16)]
print("STOP: rows off Xeon Gold 6242 or threads != 16" if len(bad) else "cpu_model ok")
print(bad[["run_id", "phase", "cpu_model", "threads"]].to_string(index=False))
EOF
```

Paste: the output. **STOP if it prints `STOP`.**

## Tables

Every table script takes `--dataset gg2-mj --heldout data/gg2-mj/heldout.tsv` (their defaults are `gg2-wol`). The skeleton table and the decision table use a T34 skeleton path so that T30's `results/skeleton.tsv` is not overwritten.

Primary table (3 challenger cells against `raw/sepp-prod`: `sepp-pinned` at V4-150, `bscampp` at both regions):

```bash
python workflow/scripts/within_k_table.py config/t34.yaml --dataset gg2-mj --heldout data/gg2-mj/heldout.tsv | tee results/t34-within3.txt
```

Paste: the full output.

The skeleton step reads the 200k-leaf backbone and every jplace; one task on a short node.

```bash
srun -A knightlab -p short -n 1 -c 2 --mem=64G -t 04:00:00 python workflow/scripts/skeleton_table.py config/t34.yaml --dataset gg2-mj --out results/t34-skeleton.tsv
```

Paste: the output (expect `N scored, M skipped (no accuracy rows)`, N + M = 5; a skipped cell is a DNF).

```bash
python workflow/scripts/within_k_table.py config/t34.yaml --dataset gg2-mj --heldout data/gg2-mj/heldout.tsv --accuracy results/t34-skeleton.tsv -k 0 | tee results/t34-skeleton-within0.txt
```

Paste: the full output. Descriptive (skeleton exact-edge), never a verdict.

Headline, V4-150 (primary), then full-length (secondary, equal prominence):

```bash
python workflow/scripts/decision_table.py config/t34.yaml --dataset gg2-mj --heldout data/gg2-mj/heldout.tsv --skeleton results/t34-skeleton.tsv --headline-regions V4-150 | tee results/t34-decision.txt
```

Paste: the full output.

```bash
python workflow/scripts/decision_table.py config/t34.yaml --dataset gg2-mj --heldout data/gg2-mj/heldout.tsv --skeleton results/t34-skeleton.tsv --headline-regions full-length | tee results/t34-decision-full-length.txt
```

Paste: the full output. `sepp-pinned` has no full-length cell and prints `undecidable` there; that is by design.

Query mix (stated in every headline) and the T22 overlap:

```bash
python - <<'EOF' | tee results/t34-mix.txt
import pandas as pd
h = pd.read_csv("data/gg2-mj/heldout.tsv", sep="\t")
q = h[h["query"] == 1]
print(len(q), "queries;", q["group_type"].value_counts().to_dict(), "clade share %.1f%%" % (100 * (q["group_type"] == "clade").mean()))
old = pd.read_csv("data/gg2/heldout.tsv", sep="\t")
print("queries also T22 queries:", len(set(q["leaf"]) & set(old[old["query"] == 1]["leaf"])))
EOF
```

Paste: the output.

Cost table (end-to-end per cell, the `hmmalign` rows, the one-time `hmmbuild` row with its `cpu_model`):

```bash
python - <<'EOF' | tee results/t34-cost.txt
import pandas as pd
from phylobench.summaries import end_to_end
runs = pd.read_csv("results/runs.tsv", sep="\t")
runs = runs[(runs["dataset"] == "gg2-mj") & (runs["backbone"] == "Bfull")]
cols = ["region", "aln", "arm", "query_n", "place_s", "e2e_s", "peak_mem_mb", "cpu_model", "e2e_status"]
print(end_to_end(runs)[cols].sort_values(["region", "arm", "aln"]).to_string(index=False))
align = runs[runs["arm"].isna() & runs["region"].notna() & (runs["phase"] == "align")]
print(align[["region", "aln", "wall_s", "peak_mem_mb", "cpu_model", "status"]].sort_values("region").to_string(index=False))
print(runs[runs["arm"].isna() & runs["region"].isna() & (runs["phase"] == "align")][["tool", "wall_s", "peak_mem_mb", "cpu_model", "status"]].to_string(index=False))
EOF
```

Paste: the full output.

```bash
python - <<'EOF' | tee results/t34-bins.txt
import pandas as pd
from phylobench.summaries import bin_summary
acc = pd.read_csv("results/accuracy.tsv", sep="\t")
acc = acc[acc["run_id"].str.startswith("gg2-mj/Bfull/")]
print(bin_summary(acc).to_string(index=False))
EOF
```

Paste: the output (per-bin results are descriptive; the low-similarity bins are the clade queries).

## Archive and copy to the laptop

```bash
git rev-parse HEAD > results/GIT_SHA && mkdir -p /ddn_scratch/lxxu/phylobench-archive/t34-final
```

Paste: nothing.

```bash
cp results/runs.tsv results/accuracy.tsv results/concordance.tsv results/t34-skeleton.tsv results/t34-*.txt results/GIT_SHA /ddn_scratch/lxxu/phylobench-archive/t34-final/
```

Paste: nothing.

```bash
tar czf /ddn_scratch/lxxu/phylobench-archive/t34-final/logs.tgz config/t34.yaml profiles/slurm-highmem/config.yaml logs/t34*; echo $?
```

Paste: the number.

```bash
cd /ddn_scratch/lxxu/phylobench-archive/t34-final && sha256sum runs.tsv accuracy.tsv concordance.tsv t34-skeleton.tsv t34-*.txt logs.tgz > SHA256SUMS && cat SHA256SUMS
```

Paste: the output.

On the laptop, from the repo root. The first command must print nothing.

```bash
test -e results/t34-final && echo "STOP: results/t34-final already exists"
```

Paste: the output.

```bash
scp -r lxxu@barnacle.ucsd.edu:/ddn_scratch/lxxu/phylobench-archive/t34-final results/ && cd results/t34-final && shasum -a 256 -c SHA256SUMS
```

Paste: the output.

## Result (2026-12-05, at `ab7aef4`)

S1: build 1 job; 10,000 queries (1,472 clade, 8,528 singleton), 0 non-MJ, 44 also T22 queries; prep 4 of 4 jobs, 0 errors, 0.1 node-hours; checksums in `docs/gg2.md`; archive `t34-gg2-mj.tgz` (80 MB).

S2: preflight as expected (83 tests passed, `t30-final` checksums equal to `results/`, no copy needed); dry run 24 jobs, greps 10 / 10 / 5, `code` empty, `input` only `collect_tables`. `params` also listed prep outputs (`heldout.tsv`, `backbone.sto`, `hmmbuild.run.json`, `me-tree.run.json`, `epa-ng.model`) that were built fresh at this commit, which disproves the T30 explanation (`--touch` repair); the cause is UNVERIFIED (possibly params recorded differently between the `slurm` and `slurm-highmem` profiles). The dry run scheduled none of them, and their sha256s (`logs/t34-prep-sha.txt`, five files) were unchanged after the run.

Run: 24 of 24 jobs, 0 `Error in rule`, 15.4 h wall, 11.2 node-hours (stop 80; estimate 17 to 20). `check_stage.py` all PASS. 10 `srun` steps, 0 with NTasks != 1 (`b-cn-25` 5, `b-cn-26` 5). `cpu_model`: 10 of 10 rows Intel Xeon Gold 6242, 16 threads. Skeleton step: 5 scored, 0 skipped. No DNF. Archive `t34-final/` (copied to the laptop, `shasum -c` OK).

**Headline** (`results/t34-decision.txt`): `bscampp` is **as accurate as production SEPP on amplicon queries at V4-150**; at full-length non-inferiority is **not shown**.

| Cell | within-3 diff (lower) | Verdict | mean edge diff [95% CI] |
|---|---|---|---|
| V4-150 `bscampp` (primary) | +0.0276 (+0.0175) | non-inferior | -1.38 [-1.74, -1.02] |
| full-length `bscampp` (secondary) | -0.0511 (-0.0612) | not shown | +1.16 [+0.90, +1.43] |
| V4-150 `sepp-pinned` (control) | -0.0002 (-0.0026) | non-inferior | +0.46 [+0.26, +0.65] |

Cost: `bscampp` 1,229 s / 12 GB against `sepp-prod` 4,425 s / 56 GB at V4-150; 3,929 s / 24 GB against 24,919 s / 369 GB at full-length. Full write-up: `results.md` Section 11.

## What to paste back, in order

1. S0: SHA, pytest line, T0 grep, full probe output, `sinfo` and `lscpu` lines. The user decides T0 and G1 to G5.
2. S1: build dry-run job stats, last log lines, the held-out summary, bin counts, prep dry-run stats, error count and statuses, node-hours, checksums, archive listing.
3. S2: preflight outputs, dry-run stats and greps, run log tail, daily NTasks and node-hours.
4. After the run: error count, `check_stage.py`, NTasks, node-hours, `cpu_model` check, every table, archive checksums.
