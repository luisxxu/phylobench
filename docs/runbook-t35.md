# T35 runbook: SEPP vs bscampp beta diversity on Qiita 11993

Stages S1 (update, envs, dry run), S2 (the 500-ASV pilot) and S3 (the full study). Conventions follow `docs/runbook-t34.md`:
- Run from `barnacle-login`, in `/ddn_scratch/lxxu/phylobench`, with the `phylobench` env active, inside `tmux`.
- SLURM account `knightlab`.
- One command per block; after each step, paste back what its "Paste" line says.
- The user runs everything; agents never touch the cluster.
- Never run two `snakemake` invocations in the same working directory.

The data and pipeline are in `docs/datasets/qiita.md`; the config is `config/t35.yaml`. T35 is exploratory: it has no pre-registered rule and no verdict. It reports Procrustes M² and p per UniFrac metric, plus the ASVs and reads each arm kept.

`results/runs.tsv`, `accuracy.tsv` and `concordance.tsv` are not touched: no target here plans `collect_tables`.

## Expected jobs in the dry runs

**Pilot** (`results/qiita/qiita-11993-pilot/procrustes.tsv`), 24 jobs:

| Rule | Jobs |
|---|---|
| `gg2_shipped_backbone`, `emp_backbone` | 3 each |
| `refprep_epa_ng_model`, `backbone_stockholm`, `hmmbuild`, `emp_refprep`, `emp_hmm` | 1 each |
| `qiita_queries`, `hmmalign`, `mask_hmmalign`, `sepp_prod`, `bscampp_place` | 1 each |
| `guppy_tog` | 2 |
| `qiita_rarefy`, `qiita_procrustes` | 1 each |
| `qiita_beta` | 4 |

**Full** (`results/qiita/qiita-11993/procrustes.tsv`, after the pilot), 18 jobs: the same per-dataset rules without `gg2_shipped_backbone`, `refprep_epa_ng_model`, `backbone_stockholm` and `hmmbuild`.

STOP if either dry run shows any of these: `gg2_unzip`, `gg2_download`, `gg2_build`, `gg2_mj_build`, `gg2_wol_build`, `extract_regions`, `refprep_me_tree`, `run_specs`, `collect_tables`, `evaluate`, any other arm.

## Cost estimate (UNVERIFIED)

T34 timings: V4-150 `sepp-prod` took 1,917 s for 2,703 queries on Bfull\*.
- **Pilot:** about 0.5 h for `sepp-prod`, plus `hmmbuild` on the shipped alignment (about 1 h on `long`).
- **Full:** 25,279 ASVs is about 5 h for `sepp-prod` and about 1.5 h for `bscampp`, both exclusive on `highmem`.
- **Peak memory:** SEPP about 280 GB, as in T34.
- **Ecology rules:** minutes, at 64 to 128 GB.
- **Total:** about 10 node-hours. **Cost stop: 30 node-hours** (`sacct`).

## S1: update, envs, dry run

```bash
tmux new -s t35
```

Paste: nothing.

```bash
cd /ddn_scratch/lxxu/phylobench && conda activate phylobench && git checkout main && git pull --ff-only && git rev-parse HEAD && git status --short
```

Paste: the SHA and the (empty) status.

```bash
ls -la data/gg2/shipped/sepp-reference/ && ls -la /qmounts/qiita_data/BIOM/128091/all.biom
```

Paste: the output (expect `tree.nwk`, `aligned-dna-sequences.fasta`, `raxml-info.txt`, and a 5,175,878-byte `all.biom`).

```bash
python -m pytest -q tests/test_qiita.py tests/test_qiita_scripts.py tests/test_qiita_dag.py
```

Paste: the last line.

The QIIME 2 2026.7 env (`envs/qiime2.yaml`) is built once on the login node. It is large; expect 20 to 60 minutes.

```bash
snakemake results/qiita/qiita-11993-pilot/procrustes.tsv --conda-create-envs-only --use-conda --configfile config/t35.yaml 2>&1 | tail -5
```

Paste: the output.

```bash
snakemake results/qiita/qiita-11993-pilot/procrustes.tsv -n --profile profiles/slurm-highmem --configfile config/t35.yaml > logs/t35-pilot-dryrun.txt 2>&1; grep -A30 "^Job stats" logs/t35-pilot-dryrun.txt | head -34
```

Paste: the output. STOP unless the total is 24 and every count matches the pilot table.

## S2: pilot (500 most abundant ASVs, depth 1,000)

```bash
date +%Y-%m-%dT%H:%M:%S > logs/t35.start
```

Paste: nothing.

```bash
snakemake results/qiita/qiita-11993-pilot/procrustes.tsv --profile profiles/slurm-highmem --configfile config/t35.yaml 2>&1 | tee logs/t35-pilot.log
```

Paste: nothing until it ends; then the last 30 lines of `logs/t35-pilot.log`. On a failure, paste the failed rule's log path from the error and the last 40 lines of that log.

```bash
cat results/qiita/qiita-11993-pilot/retained.tsv results/qiita/qiita-11993-pilot/procrustes.tsv; head -3 results/qiita-11993-pilot/regions/asv/qiita_queries.log
```

Paste: the output. Expect both arms to keep most of the 500 ASVs, `samples` near 441, and two Procrustes rows. Wait for the agent's go before S3.

## S3: full study (25,279 ASVs, depth 10,000)

```bash
snakemake results/qiita/qiita-11993/procrustes.tsv -n --profile profiles/slurm-highmem --configfile config/t35.yaml > logs/t35-dryrun.txt 2>&1; grep -A30 "^Job stats" logs/t35-dryrun.txt | head -34
```

Paste: the output. STOP unless the total is 18 and the counts match the full table.

```bash
snakemake results/qiita/qiita-11993/procrustes.tsv --profile profiles/slurm-highmem --configfile config/t35.yaml 2>&1 | tee logs/t35.log
```

Paste: nothing until it ends; then the last 30 lines of `logs/t35.log`.

```bash
cat results/qiita/qiita-11993/retained.tsv results/qiita/qiita-11993/procrustes.tsv
```

Paste: the output.

```bash
for f in results/qiita-11993/shipped/asv/raw/sepp-prod/sepp.run.json results/qiita-11993/shipped/asv/align/hmmalign.run.json results/qiita-11993/shipped/asv/hmmalign/bscampp/place.run.json; do python -c "import json,sys;d=json.load(open(sys.argv[1]));print(sys.argv[1].split('/')[-2], d['status'], round(d['wall_s']), round(d['peak_mem_mb']), d['mem_source'], d['cpu_model'])" "$f"; done
```

Paste: the three lines (status, wall seconds, peak MB, memory source, CPU).

```bash
sacct -X -n -P -u lxxu -A knightlab -S "$(cat logs/t35.start)" --format=Elapsed,NNodes | awk -F'|' '{n=split($1,d,"-"); days=(n==2)?d[1]:0; t=(n==2)?d[2]:d[1]; split(t,h,":"); s+=(days*24+h[1]+h[2]/60+h[3]/3600)*$2} END{printf "%.1f node-hours\n", s}'
```

Paste: the output.

Copy the plots to your laptop to view them, run from the laptop:

```bash
scp barnacle.ucsd.edu:/ddn_scratch/lxxu/phylobench/results/qiita/qiita-11993/*/procrustes.png .
```

## Reading the result

Report M² and p per metric, the retained ASV and read fractions per arm, and the cost:
- Small M² (near 0) with p = 0.001: the two ordinations agree.
- A large M² is a difference in community-level conclusions; examine it before telling users bscampp changes nothing downstream.

Both trees are `guppy tog` best placements on the same reference and rarefied table, so the comparison isolates placement. The fact is recorded in `TICKETS.md` T35 and in `results.md` by a close-out PR, as for T34.
