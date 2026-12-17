# AGP Gut Microbiome

American Gut Project (Qiita study 10317) data for two related projects:

- `icw/`: **ICW**, Comparative Analysis of Human Gut Microbial Networks
- `fp/`: **FP**, Predicting Human Health Outcomes from the Gut Microbiome
- `shared/`: database, cohort building blocks, feature table, pre-analysis

Data lives in `data/`, outputs in `results/{shared,icw,fp}/` (both git-ignored).
All paths are defined in `shared/paths.py`.

## Setup

Python (everything except SPIEC-EASI, including the Snakemake workflow):

```bash
conda activate agp
pip install -e .
```

R (network construction with NetCoMi / SPIEC-EASI, ICW only):

```bash
mamba env create -f envs/netcomi.yml   # creates env "agp-netcomi"
```

LaTeX (papers in `paper/`, Springer LNCS template):

```bash
mamba env create -f envs/tex.yml   # creates env "tex" with Tectonic
```

## How to use

Run from the repository root, in this order. Each step reads the output of the
previous ones.

### Shared

| Step                                   | Command                                                                                               | Output                                                                                                                                                     |
| -------------------------------------- | ----------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 1. Metadata database                   | `python shared/db/build_db.py`                                                                        | `data/AGP.duckdb` (downloads metadata if missing)                                                                                                          |
| 2. Metadata pre-analysis (optional)    | `python shared/preanalysis/metadata_counts.py`<br>`python shared/preanalysis/metadata_missingness.py` | `results/shared/metadata_*`                                                                                                                                |
| 3. Download feature table              | `python shared/features/fetch.py`                                                                     | `data/raw/features/<context>/` (~1.5–2 h, resumable)                                                                                                       |
| 4. Process feature table               | `python shared/features/process.py`                                                                   | `data/features/asv_counts.biom`, `data/features/samples.tsv`                                                                                               |
| 5. Taxonomy                            | `python shared/features/taxonomy.py`                                                                  | `data/features/taxonomy.tsv` (downloads Greengenes2 reference if missing). Needed for `--level genus`; re-run after step 4 or after changing `GG2_RELEASE` |
| 6. Feature QC (optional, console only) | `python shared/preanalysis/bloom_counts.py`<br>`python shared/preanalysis/read_depth.py`              | reads removed by bloom filter; read depth and sample flow per cohort                                                                                       |

### ICW

ICW runs as a Snakemake workflow (`icw/Snakefile`, settings in `icw/config.yaml`), in the
`agp` env, from the repository root. It needs shared steps 1 and 3–5 (step 5 only for
`genus`); steps 2 and 6 are optional.

```bash
snakemake -s icw/Snakefile --cores 4 --resources mem_mb=4500 -n
```

```bash
snakemake -s icw/Snakefile --cores 4 --resources mem_mb=4500
```

The first command is a dry run: it lists what would run. Snakemake reruns a step when its
input, settings or script change, and every step after it (each rule lists its script as input). A change to `spiec_easi.R`
rebuilds all SPIEC-EASI networks, so always do the dry run first.
`mem_mb` limits the memory Snakemake uses in total (about 3 SPIEC-EASI networks at once).

| Step | Script | Output |
| --- | --- | --- |
| Cohort | `icw/cohorts.py --cohort <cohort>` | `data/cohorts/icw/<cohort>.tsv`, `results/icw/<cohort>/cohort_summary.tsv` |
| Network input | `icw/network_input.py` | `data/networks/icw/<cohort>/<level>/` |
| Balance of cases and controls | `icw/check_balance.py` | `results/icw/<cohort>/balance.txt` (read it for every new cohort; D15) |
| Check the choices | `icw/networks/check_choices.py` | `results/icw/<cohort>/<level>/choices.txt` (D14) |
| Correlation networks | `icw/networks/correlation.py` | `results/icw/<cohort>/<level>/correlation/edges.tsv` |
| SPIEC-EASI networks | `icw/networks/spiec_easi.R`, one job per network | `results/icw/<cohort>/<level>/spiec_easi/<network>.{edges,info}.tsv` |
| Compare networks | `icw/networks/compare.py` | `results/icw/<cohort>/<level>/comparison.txt` |

- Levels: `asv` (primary; D4) and `genus`, set in `icw/config.yaml`.
- New disease: add it to `COHORTS` in `icw/cohorts.py`, with its own `balance` settings
  (year, age, sex; procedure in D16), and to `cohorts` in `icw/config.yaml`.
  It gets its own control groups, as large as its case group and with the same sex ratio. If there are not enough
  controls for `control_groups`, the network input stops and says how many fit.
- Logs: `results/icw/<cohort>/<level>/logs/`.
- Every script can also be run by hand (see its docstring), e.g.
  `mamba run -n agp-netcomi Rscript icw/networks/spiec_easi.R --cohort depression --level asv --network group_01`.

### FP

| Step               | Command                  | Output                                              |
| ------------------ | ------------------------ | --------------------------------------------------- |
| 7. Baseline model  | `python fp/train.py`     | console: metrics over 5×3 CV                        |
| 8. Model benchmark | `python fp/benchmark.py` | `results/fp/benchmarks/<date>_penalty_x_weighting/` |

### Paper

The ICW paper is in `paper/icw/` (`main.tex`, `references.bib`). Build the PDF with:

```bash
cd paper/icw && mamba run -n tex tectonic main.tex
```

Tectonic downloads missing LaTeX packages on the first build. `main.pdf` is not committed.

## Data processing

### Shared: metadata

- **Source:** Qiita sample information for study 10317, loaded into DuckDB as
  table `agp_metadata` (all columns as text).
- **Cohort building blocks** (`shared/cohorts.py`), reused by ICW and FP:
  - fecal samples (`host_body_site = UBERON:feces`);
  - no other diagnosed condition or mental illness (missing counts as absent);
  - no antibiotics in the last 6 months ("not in the past year" and "Year" are allowed; missing counts as allowed);
  - one random sample per subject (`one_sample_per_subject`, seed 42).

### Shared: 16S feature table

Exact sequence variants (ASVs) from Deblur. Steps:

1. **Download** (`fetch.py`):
   - All fecal samples of the DB that exist in the redbiom context
     `Deblur_2021.09-Illumina-16S-V4-150nt-ac8c0b` (V4, 150 nt; D2).
   - Stored unchanged with every prep (sample IDs `<sample>.<prep>`).
   - redbiom data is not fixed, so `fetch_info.json` records the download dates.
   - Current numbers: 24,737 of 30,545 fecal samples, 26,144 sample-preps, 908,787 ASVs.
2. **Processing** (`process.py`), in this order (bloom removal before depth
   filtering, as in McDonald et al. 2018):
   1. **Remove bloom ASVs:** the top-10 list of Amir et al. 2017 (D3,
      `shared/reference/bloom_seqs_amir2017_top10.fna`). Removes 23.4% of all
      reads (median 2.8% per sample).
   2. **One prep per sample:** the prep with the most reads after bloom
      removal (D6). Duplicate preps are mostly identical copies, failed runs or
      re-sequencing; no split runs were found.
   3. **Depth filter:** at least 1,250 reads after bloom removal (D8, McDonald et al. 2018).
   4. Drop ASVs without reads.
   - Result: 23,871 samples, 896,866 ASVs. Sample IDs are plain `sample_name`s.
3. **Taxonomy** (`taxonomy.py`, D5): exact lookup of each ASV sequence in
   Greengenes2 2024.09 (`taxonomy.asv.tsv.gz`; release set in `shared/paths.py`).
   GG2 placed millions of Qiita V4 ASVs into its genome-based tree, so no
   classifier is needed. 97.8% of ASVs (99.99% of reads) are found; 97.8% of
   reads have a named genus. Names follow GTDB 220 (e.g. `Bacillota`,
   `Blautia_A_141781`).

### ICW: network comparison

1. **Cohorts** (`icw/cohorts.py`): defined from metadata only, e.g. `depression`:
   - base: fecal, no other conditions, no antibiotics in the past 6 months;
   - case: depression `true` (survey from 2016 or Microsetta v2);
   - control: an explicit "no" to mental illness (2016 survey, v2, or the old 2013-2016
     question); "false" alone is a no-answer default (D15).
   - The cohort file contains **all** matching samples. The filters below
     are applied when the network input is built.
2. **Network input** (`icw/network_input.py`):
   1. keep cohort samples that are in the processed ASV table (16S data, ≥ 1,250 reads),
      collected 2016 or later, from adults (≥ 18) (balance, D15);
   2. one random sample per subject (seed 42; D12), after step 1, so a subject
      is only lost if none of its samples is usable;
   3. `--level genus` (needs `data/features/taxonomy.tsv` from step 5): sum
      ASVs per GG2 genus (keyed on family + genus); ASVs without a named genus
      are dropped (~2.2% of reads). `--level asv` keeps ASVs;
   4. prevalence filter: keep a feature if it reaches the threshold in either
      group (default ≥ 30%, provisional; D11, D13). Both groups get the same nodes;
   5. write raw counts. SPIEC-EASI does its own CLR transform, and the data is not rarefied (D10).
   - Depression cohort (2026-12-15): 166 cases, 2,698 controls; 167 ASVs (69% of reads,
     46% zeros).
3. **Networks**, each built for all controls, for the cases, for 12 random control groups
   of the case-group size without shared people and with the cases' sex ratio, for the
   rest of the controls without each group, and for shuffled controls:
   - **Correlation** (`icw/networks/correlation.py`): Pearson on CLR values, pseudocount 1,
     every pair of features has an edge (D14).
   - **SPIEC-EASI** (`icw/networks/spiec_easi.R`, NetCoMi): neighborhood selection, sparsity
     chosen by StARS (D11) on a λ grid from λ_max to λ_max/10 (D14). Runs on one core, because parallel SpiecEasi fails in this env.
4. **Comparison** (`icw/networks/compare.py`, D14, D17): Pearson (primary) and RMSD of the edge
   weights, the same for both methods. Cases vs. all controls is compared with a baseline:
   each control group vs. the rest of the controls. Reported descriptively, no p-value.
   - Result (ASV, 2026-12-15, D15-D17): correlation network, case 0.721 vs. baseline 0.745
     (0.719-0.762), more different than 11 of 12 control groups; SPIEC-EASI, case 0.725 vs.
     baseline 0.718 (0.671-0.760).

### FP: prediction (metadata baseline)

`fp/train.py` (and `fp/benchmark.py` with the same data steps):

1. fecal samples from the DB;
2. target `ibd`: only "Diagnosed by a medical professional …" (1) and
   "I do not have this condition" (0); other answers are dropped;
3. one random sample per subject (seed 42);
4. features from `fp/features.py`, cleaned by `fp/preprocessing.py`;
5. pipeline: categorical → most-frequent imputation + one-hot; numeric →
   median imputation + standardization; logistic regression;
6. evaluation: repeated stratified 5-fold CV (3 repeats, seed 42). Main metric
   PR-AUC (baseline = prevalence, 3.4%).

The microbiome is not used in FP yet. Microbiome features will come from
`data/features/asv_counts.biom` (same feature table as ICW).
