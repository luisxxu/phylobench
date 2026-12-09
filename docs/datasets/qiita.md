# Qiita study tables (T35)

Real Qiita Deblur tables, placed with `sepp-prod` and `hmmalign/bscampp` to check that swapping SEPP for bscampp leaves beta diversity unchanged. **Neither placement is truth; T35 is exploratory and has no verdict.**

## Source

| | |
|---|---|
| Study | Qiita 11993, "Gut microbiota is associated with obesity and cardiometabolic disease in a population in the midst of Westernization" (public) |
| Artifact | 128091, Deblur 2021.09, `BIOM: all.biom`, Trimming (length: 150), target subfragment V4 |
| Path (Barnacle) | `/qmounts/qiita_data/BIOM/128091/all.biom` |
| Shape | 25,279 ASVs x 441 samples, every ID a 150-nt sequence |
| First four bases | `TACG` 22,884, `AACG` 942, `TACA` 376, `CACG` 251 (V4 after 515F) |
| Sample depth | 5th 10,185, 10th 16,898, 25th 21,337, 50th 25,629 |

No checksum is published; `qiita_queries` prints the BIOM's sha256 to its log. Probed 2026-12-09.

Rejected while choosing: Qiita 15278 (artifact 183287) and 14237 (178876) start like 341F V3 reads (`TGGG`, `TGAG`, `TAGG`), not V4, although 15278 is labelled V4. No public Qiita full-length 16S table is usable: redbiom has no PacBio or full-length context, and EMP500's full-operon table (artifact 119905) has 285 hashed features with no sequences and a median depth of 1,366.

## Pipeline (`workflow/rules/qiita.smk`)

- **Reference:** the as-shipped GG2 2022.10 SEPP reference, the one production uses, not Bfull\*. `gg2_shipped_backbone` links `data/gg2/shipped/{tree.nwk,aligned-dna-sequences.fasta,raxml-info.txt}` to the unzipped `sepp-reference/`, so `refprep_epa_ng_model`, `backbone_stockholm` and `hmmbuild` run once on backbone `shipped`. Each `qiita-*` dataset links to them through the `emp_*` link rules, as EMP does.
- **Queries:** `qiita_queries` renames the sorted ASVs `asv000001`... (`names.tsv` keeps the map) into region `asv`: the ASV as deposited, no primer trimming. A config `top: n` keeps only the n most abundant ASVs (the pilot).
- **Placement:** `sepp_prod` and `hmmalign` -> `mask_hmmalign` -> `bscampp_place`, unchanged from the benchmark, then `guppy_tog` on both jplaces, so the two insertion trees differ only by placement.
- **Ecology:** `qiita_rarefy` keeps the ASVs that both trees contain and rarefies once (biom-format `subsample`, seed 0, config `depth`). `retained.tsv` reports the ASVs and reads each arm kept. `qiita_beta` runs unweighted and weighted normalized UniFrac (`unifrac`) and PCoA (scikit-bio) from `envs/qiime2.yaml`, the libraries `q2-diversity` calls.
- **Comparison:** `qiita_procrustes` runs Procrustes of bscampp onto sepp-prod on the first 5 axes and a permutation p over 999 row shuffles with seed 0 (`phylobench.qiita`, matching `scipy.spatial.procrustes` and `q2-diversity procrustes-analysis`). It writes `results/qiita/<dataset>/procrustes.tsv` and one PNG per metric.
- **Measurement:** only the placement and alignment jobs go through the harness; the ecology rules are unmeasured.

Config: `config/t35.yaml`. Runbook: `docs/runbook-t35.md`.
