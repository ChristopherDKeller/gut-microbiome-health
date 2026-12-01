# AGP Gut Microbiome

American Gut Project (Qiita study 10317) data for two related projects:

- `icw/`: **ICW**, Comparative Analysis of Human Gut Microbial Networks
- `fp/`: **FP**, Predicting Human Health Outcomes from the Gut Microbiome
- `shared/`: database, cohort building blocks, feature table, pre-analysis

Data lives in `data/`, outputs in `results/{shared,icw,fp}/` (both git-ignored).
All paths are defined in `shared/paths.py`.

## Setup

Python (everything except the network step):

```bash
conda activate agp
pip install -e .
```

R (network construction with NetCoMi / SPIEC-EASI, ICW only):

```bash
mamba env create -f envs/netcomi.yml   # creates env "agp-netcomi"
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

| Step                      | Command                                                                                         | Output                                      |
| ------------------------- | ----------------------------------------------------------------------------------------------- | ------------------------------------------- |
| 7. Cohorts                | `python icw/cohorts.py`                                                                         | `data/cohorts/icw/<cohort>.tsv`             |
| 8. Network input          | `python icw/network_input.py --cohort depression --level genus --min-prevalence 0.3`            | `data/networks/icw/<cohort>/<level>/`       |
| 9. Sample-size experiment | `mamba run -n agp-netcomi Rscript icw/networks/sample_size.R --cohort depression --level genus` | `results/icw/sample_size/<cohort>/<level>/` |

`--level` is `genus` (default, primary level; D4) or `asv` (robustness check).
Step 9 ends with a human-readable `summary.txt` (full network vs. average of
the subsamples). For existing results it can be rebuilt without rerunning the
networks: `mamba run -n agp-netcomi Rscript icw/networks/summarize_sample_size.R --cohort depression --level genus`.

### FP

| Step               | Command                  | Output                                              |
| ------------------ | ------------------------ | --------------------------------------------------- |
| 7. Baseline model  | `python fp/train.py`     | console: metrics over 5×3 CV                        |
| 8. Model benchmark | `python fp/benchmark.py` | `results/fp/benchmarks/<date>_penalty_x_weighting/` |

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
   - base: fecal, no other conditions, no recent antibiotics;
   - case: `mental_illness_type_depression = true`;
   - control: explicit `false` only (missing answers are dropped; D13).
   - The cohort file contains **all** matching samples. The filters below
     are applied when the network input is built.
2. **Network input** (`icw/network_input.py`):
   1. keep cohort samples that are in the processed ASV table (16S data, ≥ 1,250 reads);
   2. one random sample per subject (seed 42; D12), after step 1, so a subject
      is only lost if none of its samples is usable;
   3. `--level genus` (needs `data/features/taxonomy.tsv` from step 5): sum
      ASVs per GG2 genus (keyed on family + genus); ASVs without a named genus
      are dropped (~2.2% of reads). `--level asv` keeps ASVs;
   4. prevalence filter: keep a feature if it reaches the threshold in either
      group (default ≥ 30%, provisional; D11, D13). Both groups get the same nodes;
   5. write raw counts. SPIEC-EASI does its own CLR transform, and the data is not rarefied (D10).
   - Depression cohort: 166 cases, 3,896 controls; 131 genera (86% of reads,
     43% zeros) or 163 ASVs (66% of reads, 51% zeros).
3. **Networks** (R, NetCoMi): SPIEC-EASI with neighborhood selection, sparsity
   chosen by StARS (D11). Runs on one core, because parallel SpiecEasi fails in this env.
4. **Sample-size experiment** (`icw/networks/sample_size.R`, D7):
   - networks from all controls and from 10 random subsamples of the case-group size;
   - compares edge overlap (signed Jaccard) and global properties.
   - Result (2026-11-25, before D13; to be rerun): global properties shift with n, and two same-sized control
     networks share only ~24% (genus) / ~23% (ASV) of their edges. Genus does
     not reduce this noise; sample size is the limiting factor.
   - Consequence: cases are compared with size-matched control subsamples, not with the full control group.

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
