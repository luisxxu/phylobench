# T37 runbook: EMP beta diversity across placement arms (local)

sepp-prod, bscampp, apples2 and dipper-m placements of `emp-100k` on Bfull\* (V4-150, hmmalign; T22) are compared downstream:
1. One insertion tree per arm: top-LWR placement per ASV resolved into the jplace tree by miint `tree_resolve_placement`; for dipper-m, DIPPER's own output tree (`dipper.nwk`), because the DIPPER adapter's jplace keeps only the edge (distal and pendant lengths are null). APPLES-2's jplace holds its own least-squares backbone with negative lengths: those are clamped to 0, and placements onto their edge (`results/t37/trees/{arm}.log` gives the counts).
2. One shared table: ASVs in `emp-100k` ∩ ASVs in the EMP qc_filtered BIOM ∩ ASVs placed by all four arms, restricted to samples with `empo_3`, rarefied once to 1,000 reads (seed 0).
3. Per arm: unweighted UniFrac, PCoA (5 axes), PERMANOVA ~ `empo_3` (999 permutations, seed 0; R² recovered from pseudo-F).
4. Each arm against sepp-prod: Mantel (Pearson, two-sided, 999 permutations) on UniFrac, Procrustes (5 axes, 999 permutations) on PCoA.

**EMP has no truth: this is agreement between arms, never accuracy.** apples2 caveat: GG2 truth was seeded by uDance (APPLES-2).

**Platform deviation (user decision 2026-12-12, cluster full):** the T37 rules run on the user's Mac (M1 Pro, 8 cores, 16 GB), not x86_64 Linux. No placement tool runs here; only the ecology steps, which are not cost-measured.

Engine: DuckDB 2.0.1 (`python-duckdb` in `envs/phylobench.yaml`) + community extension `miint` v1.2.1, checked on every connect (`workflow/scripts/t37_common.py`). Mantel is numpy (`phylobench.t37.mantel`): miint's `skb_mantel` shells out to an unpinned `skb-arrow` install via `uv`.

## Inputs (`data/t37/`, gitignored)

| File | Source |
|---|---|
| `emp_deblur_150bp.qc_filtered.biom` | user download, sha256 `1f6b2a05…059f` (checked by `t37_table`) |
| `emp_qiime_mapping_release1.tsv` | user download, sha256 `98343e56…bd81` (checked by `t37_table`) |
| `queries.fasta` | Barnacle `results/emp-100k/regions/V4-150/queries.fasta` (ASV name ↔ sequence) |
| `{sepp-prod,bscampp,apples2}.jplace` | Barnacle `results/emp-100k/Bfull/V4-150/{raw/sepp-prod,hmmalign/bscampp,hmmalign/apples2}/placements.jplace` |
| `dipper-m.nwk` | Barnacle `results/emp-100k/Bfull/V4-150/hmmalign/dipper-m/dipper.nwk` |

## S1: copy the placements (user, from the Mac, in this checkout)

```bash
scp barnacle.ucsd.edu:/ddn_scratch/lxxu/phylobench/results/emp-100k/regions/V4-150/queries.fasta data/t37/queries.fasta
```

```bash
for a in raw/sepp-prod hmmalign/bscampp hmmalign/apples2; do scp barnacle.ucsd.edu:/ddn_scratch/lxxu/phylobench/results/emp-100k/Bfull/V4-150/$a/placements.jplace data/t37/${a#*/}.jplace; done
```

```bash
scp barnacle.ucsd.edu:/ddn_scratch/lxxu/phylobench/results/emp-100k/Bfull/V4-150/hmmalign/dipper-m/dipper.nwk data/t37/dipper-m.nwk
```

```bash
ls -la data/t37
```

Expect 7 files.

## S2: pilot (500 samples)

```bash
conda activate phylobench && PYTHONPATH=src snakemake results/t37/pilot/procrustes.tsv -c 8 --configfile config/t37.yaml
```

Each rule takes all 8 cores, so jobs run one at a time and DuckDB holds at most `memory_limit` (10 GB). Check `results/t37/pilot/retained.tsv` (features, samples, reads per stage) and the three result tables.

## S3: full run

```bash
conda activate phylobench && PYTHONPATH=src snakemake results/t37/full/procrustes.tsv -c 8 --configfile config/t37.yaml
```

Insertion trees are shared with the pilot. Measured on an M1 MacBook Pro (2026-12-12): trees, table and UniFrac/PCoA/PERMANOVA ~7 min; the comparison step 93 min (three 999-permutation Mantels on 12,431 samples) and 6.3 GB peak.

## S4: figures

```bash
conda activate phylobench && PYTHONPATH=src snakemake results/t37/full/figures/t37_pcoa.png -c 1 --configfile config/t37.yaml
```

`results/t37/full/figures/`: `t37_effect_sizes.png` (PERMANOVA R², Mantel r, Procrustes M²), `t37_pcoa.png` (PC1/PC2 per arm by `empo_2`, axis signs matched to sepp-prod), `t37_agreement.png` (hexbin of each arm's UniFrac against sepp-prod on 1,000,000 random pairs, seed `seed`), `t37_habitat_signal.png` (same-`empo_3` vs different-`empo_3` pair distances per arm, on the same pairs).

## S5: rarefaction replicates (user, 2026-12-13)

```bash
conda activate phylobench && PYTHONPATH=src snakemake results/t37/replicates/r2.tsv -c 8 --configfile config/t37.yaml
```

Runs `seed-1` … `seed-10` (`config/t37.yaml`) re-rarefy the shared table and rerun UniFrac, PCoA and PERMANOVA per arm with that seed; with `full` (seed 0) that is 11 seeds. No Mantel/Procrustes per seed. `{arm}.unifrac.parquet` is a Snakemake `temp()` file, so a seed's distances are deleted once nothing in the run reads them (~2.4 GB per seed otherwise). Outputs: `results/t37/replicates/r2.tsv` (per arm: `seeds, r2_mean, r2_sd, r2_min, r2_max`, and the paired gap to sepp-prod `gap_mean, gap_min, gap_max, seeds_above_reference`) and `t37_r2_replicates.png`.

## S6: midpoint / pendant-0 sensitivity (user, 2026-12-13)

```bash
conda activate phylobench && PYTHONPATH=src snakemake results/t37/midpoint/procrustes.tsv -c 8 --configfile config/t37.yaml
```

Run `midpoint` (`insertion: midpoint`) builds `results/t37/trees-midpoint/{arm}.parquet`: each arm's top edge is matched by split onto the backbone in `sepp-prod.jplace` (the shared Bfull\*, total length 3,722.89, identical in `bscampp.jplace`), and every query is attached at that edge's midpoint with pendant length 0 (`phylobench.t37.midpoint_doc`). `dipper-m` is first mapped to edges from `dipper-m.nwk` by `phylobench.dipper_adapter`. So arms differ only in the edge they chose: APPLES-2's re-estimated backbone lengths and every tool's own pendant lengths are gone. Same table, depth and seed as `full`; outputs as `full`, under `results/t37/midpoint/`.

## Outputs (`results/t37/{run}/`)

- `retained.tsv`: `stage, features, samples, reads` for `biom`, `emp-100k`, `placed-by-all-arms`, `rarefied-1000` (and `subset-500` in the pilot)
- `permanova.tsv`: `arm, variable, samples, groups, pseudo_f, r2, p, permutations`
- `mantel.tsv`: `reference, arm, samples, r, p, permutations`
- `procrustes.tsv`: `reference, arm, samples, dims, m2, p, permutations`
- per arm: `{arm}.unifrac.parquet`, `{arm}.pcoa.parquet`, `{arm}.permanova.tsv`
