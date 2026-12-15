# Methods decisions log

Each entry has a **status**: _decided_, _proposed_ (recommended, not confirmed yet) or _open_.
Every justification is labeled:

- **[source]**: backed by a reference that was actually read and checked.
- **[own check]**: verified on our own data (the date and numbers are given).
- **[unverified]**: judgment or memory; needs a source before it goes into a paper.

---

## D1 Use Deblur ASVs, not closed-reference OTUs

**Status:** decided (2026-11-17)

- [unverified] ASVs are exact sequences. They can be collapsed to any taxonomic level later. Closed-reference OTU picking discards reads that don't match the reference.
- [unverified] FP needs exact sequences for sequence embeddings (e.g. MGM2) and for Q4 ("which sequences drive predictions").
- Deblur method reference, cited from memory and not checked yet: Amir A. et al. (2017). Deblur rapidly resolves single-nucleotide community sequence patterns. _mSystems_ 2:e00191-16.
- [source] How Deblur works, read from https://github.com/biocore/deblur (README, `deblur/workflow.py`, `deblur/deblurring.py`; HEAD `097bdc6`, 2026-11-17):
  - It works without a reference. ASV IDs are the sequences themselves.
  - Error reads are **subtracted**, not added to the parent sequence. In `deblurring.py`: `seq_j.frequency -= correction_value`, then only sequences with frequency > 0 are kept.
  - The positive filter (SortMeRNA against the bundled `88_otus.fasta`) is only a coarse "is this 16S?" check, not a taxonomic assignment.
  - Qiita's choice between `all.biom` and `reference-hit.biom` is [unverified], because the Qiita docs returned 403.

## D2 Redbiom context `Deblur_2021.09-Illumina-16S-V4-150nt-ac8c0b`

**Status:** decided (2026-11-17)

- [own check, 2026-11-17] Coverage of the ICW depression cohort (`data/cohorts/icw/depression.tsv`, 6,525 samples):

  | group   | n     | in 150nt | in 125nt | in 100nt | only in 125nt (not 150nt) | in no context |
  | ------- | ----- | -------- | -------- | -------- | ------------------------- | ------------- |
  | case    | 210   | 189      | 115      | 189      | 0                         | 21            |
  | control | 6,315 | 4,738    | 3,970    | 4,839    | 97                        | 1,476         |

  150nt loses no cases compared with 125nt or 100nt. Most missing samples have no 16S data in any of the three contexts, so the trim length isn't why they're missing. Trimming to 100nt would add only 101 controls and give shorter, less resolved ASVs.

- [source] McDonald D. et al. (2018). American Gut: an open platform for citizen science microbiome research. _mSystems_ 3:e00031-18 (PMC5954204). Methods, "16S data processing": "a trim of 125 nt was used because one sequencing round in the American Gut used 125 cycles while the rest used 150." This explains the 97 controls that are only in 125nt.
- Open sub-issue: the cohort's 4,927 samples have 5,120 prep IDs in the 150nt context, so some samples have more than one sequencing prep. See D6.
- [own check, 2026-11-17] For **all** fecal samples in the DB (`host_body_site = UBERON:feces`): 24,737 of 30,545 are in the context. Of the 5,808 missing:
  - 411 are in the 90nt Deblur context, 96 in closed-reference Greengenes 150nt, and 193 in shotgun (Woltka) contexts. Several other V4 contexts had no AGP samples. The scan stopped before covering every context.
  - 5,123 are in none of the contexts checked. Of these, 1,987 have no `collection_timestamp`, 1,465 were collected in 2022 or later, and 1,671 before 2022.
  - Coverage by collection year: 96–97% for 2013–2018 (87% in 2015), 76–84% for 2019–2021, 35% for 2022, and about 0% from 2023.
  - [unverified] Likely reasons, none confirmed: kits registered but never returned or sequenced (no timestamp), recent samples not yet sequenced or processed (2022+), failed sequencing or too few reads, or shotgun sequencing only. The Qiita prep information would be needed to confirm this.

## D3 Remove bloom sequences

**Status:** decided (2026-11-24): remove the **top-10** list (`shared/reference/bloom_seqs_amir2017_top10.fna`), following Amir et al.'s explicit recommendation for AGP. Methods should state that ranks 11–20 hold 0.42% of all reads in the raw table (`results/shared/bloom_counts/`), so the choice barely affects the data.

**What blooms are.** [source] AGP stool samples are shipped on dry swabs without preservative, and some taxa (mostly Gammaproteobacteria such as _E. coli_) grow during transit. McDonald et al. (2018), Results, "Removal of bacterial blooms": "Escherichia coli and a few other taxa grow in transit".

**Where the sequences come from.**

- [source] Amir A., McDonald D., Navas-Molina J.A., Debelius J., Morton J.T., Hyde E., Robbins-Pianka A., Knight R. (2017). Correcting for microbial blooms in fecal samples during room-temperature shipping. _mSystems_ 2:e00199-16. doi:10.1128/mSystems.00199-16 (PMC5340865). The blooms were identified by comparing AGP samples with storage experiments and fresh-frozen samples.
- [source] The sequence files come from the companion repository https://github.com/knightlab-analyses/bloom-analyses:
  - `data/newbloom.all.fna`: 20 sequences, each 150 nt. Last changed in commit `998e5bcbe58da025e4a8009e2adfec622ffb1a73` (2016-11-10). Stored here as `shared/reference/bloom_seqs_amir2017_all20.fna`, sha256 `16a8584a…bb67c2`.
  - `data/newbloom.10.fna`: 10 sequences. Stored here as `shared/reference/bloom_seqs_amir2017_top10.fna`, sha256 `d43fb89b…544721`.
  - Repo HEAD when downloaded on 2026-11-17: `cf4188655a6448a7d9041523af1419419617f03c`.
  - `data/bloom_taxa.txt` in the same repo lists each sequence with its "Storage Change", "Freeze-Thaw change" and Greengenes taxonomy. [own check] The top-10 file holds exactly the 10 sequences with the highest storage change.
- [source] Amir et al. (2017): "For analysis of the AGP cohort, we recommend removal of the sequences of the top 10 candidate blooming bacterial taxa." (via a fetched read of the full text, not yet re-read by us).

**Why the published data needs filtering.** [own check, 2026-11-17] We fetched 40 random depression-cohort samples (36 found) from the D2 context. 15 of the 20 bloom sequences were present, 35 of 36 samples contained bloom reads, and bloom reads made up a median of 18.2% of each sample's reads (maximum 91.5%). The published Qiita/redbiom tables are therefore **not** bloom-filtered. McDonald et al. (2018) filtered blooms in their own pipeline ("Following processing by Deblur, previously recognized bloom sequences were removed"). The only deposit they call bloom-filtered is the figshare table of their 9,511 samples.

**How the list was built** [source: `ipynb/identify-candidate-blooms.ipynb` in bloom-analyses, read 2026-11-19]:

1. Candidate ASVs: significantly different between shipped AGP samples and fresh-frozen studies (PGP, UK Twins, Ercolini). Permutation test on log-normalized data, uncorrected p ≤ 0.001 and effect size > 0.1.
2. For each candidate:
   - `storage`: fold change in the room-temperature storage studies (Song: weeks 1/2/7; Mayo: days 1/4). The notebook text says "maximum", but the code computes the **mean** over time points (`storage_max = ....mean(axis=1)`).
   - `freeze_thaw`: the **minimum** AGP / fresh-frozen ratio across the three studies.
3. Bloom if (storage > 2 AND freeze_thaw > 2) OR storage > 50 OR (freeze_thaw > 2 AND not observed in the storage studies). This gives 20 ASVs.
4. Ranking: `score = storage + 0.01 × freeze_thaw`, with missing storage values set to 0. The ranking is therefore almost entirely by storage fold change.
5. `newbloom.10.fna` = the first 10 of this ranking. The notebook gives **no derived cutoff for 10**. It calls the number "a type-1/type-2 balance" and says "removal of as little as the top 8 ... greatly reduce[s] the effect of shipment".

- Consequence: ranks 15–20 have storage = 0 because they were **not observed** in the small storage studies (criterion 3), not because they don't grow. Some are strongly elevated in AGP, e.g. rank 15 _Proteus_ with freeze_thaw 20.3.

**Top 10 vs. all 20 (open).**

- [own check] The 20-sequence list includes taxa that are normal gut residents, e.g. `8fca95d1…` _Bacteroides uniformis_ (storage change 2.06) and two Lactobacillaceae. Removing these could remove real signal, especially network nodes.
- [unverified] It's unclear to us which list McDonald et al. (2018) actually applied, so this needs checking in their code. My earlier statement that "their own analysis removed all 20" is unverified.
- Recommendation: top 10, following Amir et al.'s explicit AGP recommendation, with all 20 as a sensitivity analysis.
- [own check, 2026-11-18, full table] 24,488 samples (the prep with the most reads, ≥1,000 reads):
  - Top-10 blooms make up on average 22.5% of reads per sample. Ranks 11–20 make up 0.33%, which is only 1.9% of all bloom reads. **The top-10 vs. all-20 choice barely changes the data.**
  - _E. coli_ (`04195686…`) alone accounts for 72% of bloom reads: present in 91.5% of samples, mean relative abundance 16.5%.
  - The _B. uniformis_ bloom ASV (rank 14) is practically absent (prevalence ≈ 0). The earlier argument for preferring top 10 to avoid removing a real commensal therefore does not apply to this data.
  - Why an abundance-based cutoff is not used: abundance in our data mixes real presence and transit growth. The bloom criterion in Amir et al. is growth during storage ("Storage Change" in `bloom_taxa.txt`). On that scale the clear drop is after rank 5 (78.8 → 19.3), not after rank 10.
  - [unverified] Limitation: removing the _E. coli_ ASV also removes real _E. coli_ signal, and Enterobacteriaceae are reported to be elevated in IBD (needs a source). Mention as a limitation in both papers.
  - [own check, 2026-11-25, raw table] The filter removes only the one exact _E. coli_ sequence (96.0 M reads, 17.4% of all reads). ASVs differing by 1–3 bases from it: 588 ASVs with 1.8 M reads (0.32%). The largest of them have rank correlations of about 0 with the bloom ASV across samples, so they do not behave like the bloom and stay in the data. Whether they are _E. coli_ is unknown until taxonomy (D5). Because one exact V4 sequence holds 17% of all reads, most _E. coli_ (and possibly _Shigella_, [unverified] identical in V4) collapse onto this sequence. The filter therefore removes practically all _E. coli_ signal.

**Order of steps.** [source] McDonald et al. (2018), "16S data processing": Deblur, then bloom removal, then SEPP insertion, then taxonomy, then rarefaction to at least 1,250 sequences per sample. [unverified/proposed] We also apply the read-depth filter after bloom removal, because some samples are almost entirely blooms.

## D4 Taxonomic level for networks

**Status:** changed (2026-12-03): **ASV** (prevalence-filtered) is the primary level for ICW. Genus stays available with `--level genus`.

- Reasons (user decision): genus adds a layer of abstraction that the case-control comparison does not need. ICW does not compare with other studies, which was a main argument for genus. Taxonomy can be added later for statements about specific taxa.
- [own check, 2026-12-03, controls, Pearson network, ≥ 30%] For ASV:
  - Only 14% of the 50 strongest ASV edges link two ASVs of the same genus, so genome splitting (Schloss 2021) does not dominate the network.
  - Genus can hide opposite patterns: two _Phocaeicola_A_ ASVs that differ by one base correlate at r = -0.52.
- [own check] Against ASV:
  - Networks of two control groups (n = 166) agree less: r = 0.59 (ASV) vs. 0.72 (genus). The noise per edge is the same (RMSD 0.115 vs. 0.113), but ASV edges are weaker (SD of the edge weights 0.099 vs. 0.129).
  - The prevalence filter keeps 66% of the reads (genus: 86%), and 51% of the values are zero (genus: 43%).
- Earlier decision (2026-12-01): genus, because of interpretability, comparability across cohorts and studies, avoiding genome splitting, and genus as the "reliable" 16S resolution (Matchado et al. 2021).

- [source] Liu C. et al. (2023). A guide for comparing microbial co-occurrence networks. _iMeta_ 2:e71 (PMC10989802). It treats nodes generically as "a feature (ASV/OTU/species)" and makes no recommendation about the level. It also leaves out rarefaction, sparse-data filtering and parameter choices, which "can affect the robustness of results expected."
- [unverified] My earlier claim that "comparisons are usually made at genus level" has **no source** and is withdrawn until a literature review supports or rejects it.
- Plan: test several levels (ASV with a prevalence filter, genus, family), and fix the primary level before looking at results, justified by a literature review of health-vs-disease gut network studies.
- [source, full text read 2026-11-25] Wakita Y. et al. (2018). Taxonomic classification for microbiome analysis, which correlates well with the metabolite milieu of the gut. _BMC Microbiology_ 18:188. https://doi.org/10.1186/s12866-018-1311-8
  - Finding: PC1 of the microbiome correlates with PC1 of the metabolome at family (r = 0.90) and genus (r = 0.90) level, but much less at phylum, class or order (r = 0.46–0.63). Conclusion: "Lower taxonomic ranks such as family, genus, or species are preferable".
  - Limits for our use: mouse study, extreme contrast (antibiotics vs. untreated), V1–V2 on Ion PGM, 97% OTUs with RDP and Greengenes 13_8. The question is microbiome–metabolome correlation, not networks. It supports family/genus as biologically meaningful levels but does not choose between them for networks.
  - Unassigned taxa: empty labels ("g\_") were treated as unidentifiable. Identified reads by rank: phylum 99.9%, family 82.9%, genus only 37.5% in mouse gut; the authors attribute this to mouse taxa being less well represented in references than human taxa. They therefore also built sequence-similarity-based family/genus groups so that unidentified bacteria were included.
- ResearchGate threads ("Which taxonomic level to use…", "At what taxonomic level do you compare bacterial communities…"): forum opinions, **not citable**. Recurring points: the level depends on the question and on amplicon length; short regions make species unreliable; 5–20% unclassified at genus level is typical; options for unclassified reads are deleting them, lumping them into one column, or assigning them to the lowest known rank.
- Handling unassigned ASVs (options, to decide after D5 when the actual assignment rates are known):
  - (a) drop them and report the lost read fraction;
  - (b) lump all unassigned into one node — **not suitable for networks**, because one artificial node mixes unrelated taxa and creates spurious edges [my judgment];
  - (c) collapse to the lowest assigned rank as its own node (e.g. "Lachnospiraceae, genus unassigned"). Keeps the reads, but these nodes are heterogeneous;
  - (d) stay at ASV level with a prevalence filter (no taxonomy needed for the nodes).
- Next step for this decision: measure, per rank, the share of reads and ASVs assigned in our data once taxonomy (D5) exists.
- [own check, 2026-11-25] ASV level is feasible. Of 896,866 ASVs across 23,871 samples, prevalence ≥ 10% leaves 421 ASVs (82.4% of reads) and ≥ 20% leaves 215 ASVs (71.4%). Among the 186 depression cases, ≥ 10% leaves 454 ASVs.
- ASVs vs. OTUs [sources, titles/DOIs checked, contents not read yet]:
  - Callahan et al. (2017). Exact sequence variants should replace operational taxonomic units in marker-gene data analysis. _ISME J_. https://doi.org/10.1038/ismej.2017.119 (for ASVs: exact, reproducible, comparable across studies).
  - Schloss (2021). Amplicon Sequence Variants Artificially Split Bacterial Genomes into Separate Clusters. _mSphere_. https://doi.org/10.1128/msphere.00191-21 (against ASVs: multiple 16S copies of one genome become separate ASVs).
- [my judgment] OTU clustering is not pursued. It adds an arbitrary threshold, de novo OTUs depend on the dataset (bad for ICW Q2 and FP Q3), and it gives up D1. The redundancy it would fix is also removed by collapsing to genus.
- [my judgment] ICW Q2 (independent cohorts) argues for genus: cohorts with a different 16S region or trim length share no ASVs, but genera can be matched.

## D5 Taxonomy reference

**Status:** proposed: Greengenes2 **2024.09** by exact ASV lookup (in the `agp` env, no QIIME 2 plugin needed; `shared/features/taxonomy.py`)

- [source: GG2 release README, http://ftp.microbio.me/greengenes_release/2022.10/00README] Greengenes2 is built on the whole-genome Web of Life phylogeny, updated with full-length 16S records (GTDB, LTP, SILVA, Karst et al.) using uDance; then "approximately 20,000,000 16S V4 ASVs from Qiita are inserted into the tree using DEPP". `2022.10.taxonomy.asv.tsv.gz` gives the taxonomy per ASV sequence (8.3 M of them are 150 nt).
- [own check, 2026-11-25] Exact match of `data/features/asv_counts.biom` against that file:
  - 855,937 of 896,866 ASVs (95.4%) matched, covering **99.97% of reads**.
  - Reads named at phylum 100%, family 99.8%, **genus 97.5%**, species 87.0%.
  - All 140 network ASVs of the depression cohort matched; 137 have a genus.
- Note: GG2 names are GTDB-style and split some genera (e.g. `g__Blautia_A_141781`), which differs from SILVA/NCBI names in the literature.
- **Switched to 2024.09 (2026-11-25).** [source: GG2 00CHANGELOG, http://ftp.microbio.me/greengenes_release/2024.09/00CHANGELOG] Same backbone and topology, "approximately 2.3M additional V4 ASV fragments", GTDB 220 (revised phylum names, e.g. Bacillota), LTP 08 2023.
  - [own check] Coverage: 876,809 of 896,866 ASVs (97.8%), **99.99% of reads**; reads named at genus 97.8%, species 92.2% (2022.10: 95.4%, 99.97%, 97.5%, 87.0%).
  - Name changes vs. 2022.10 (shared ASVs): phylum 85.7% (renaming, e.g. Firmicutes → Bacillota), family 6.3%, **genus 18.8%**.
  - Depression genus input: 123 genera at ≥ 30% prevalence (85.3% of reads, 40.2% zeros).

- [unverified] Greengenes2 (2022.10) is proposed, because its backbone is said to contain V4 ASVs so Deblur 150nt ASVs could be assigned directly. Reference from memory, not checked: McDonald D. et al. (2023). Greengenes2 unifies microbial data in a single reference tree. _Nature Biotechnology_. This needs to be verified, including whether 150nt V4 ASVs map directly.
- The alternative is SILVA with a naive Bayes classifier.

## D6 Samples with more than one prep in the context

**Status:** decided (2026-11-24): keep the prep with the most reads after bloom removal; ties go to the lowest prep ID. Duplicate preps look like re-sequencing after failed or shallow runs (see below), so merging would mostly add junk reads and inflate depth unevenly.

- [own check] 5,120 prep IDs map to 4,927 samples. The options are to merge the preps (`redbiom --resolve-ambiguities merge`) or keep the prep with the most reads. Not decided yet.
- [own check, 2026-11-17] Across all fecal samples, 1,299 have more than one prep (1,193 with 2, 104 with 3, 2 with 4). These come from 84 of the 101 preps. In 40 such samples (83 sample-preps):
  - Often one prep is nearly empty. 20 of 83 have fewer than 1,000 reads, e.g. 7 vs. 12,896 reads. The median ratio of the highest to lowest read count per sample is 11.
  - Bray-Curtis dissimilarity between preps of the same sample has median 0.55 (IQR 0.05–0.95), compared with 0.92 between different samples. When both preps are deep, they look like technical replicates (BC ≈ 0.05). The high values come from the near-empty preps.
  - [unverified] Interpretation: these are re-sequencing runs after a failed or shallow run. This is not confirmed from Qiita's prep documentation.
- `fetch.py` keeps all preps (sample IDs `<sample>.<prep>`) so that this decision can be made in `process.py`.
- Implemented in `shared/features/process.py`, step 2.
- [own check, 2026-11-25, all 1,299 multi-prep samples, top two preps each] Should preps be merged instead?
  - **390 identical counts:** almost all from the prep pair 129742+131944, i.e. the same data stored as two preps. Merging would double-count them.
  - **407 second prep shallow** (< 1,250 reads): a failed or shallow run. Merging adds little.
  - **201 similar** (Bray-Curtis < 0.2): technical replicates. Merging would be defensible, but it would give these samples more depth than others.
  - **238 very different** (BC ≥ 0.5): 230 of them from the prep pair 129190+133649, both preps deep (median 14k vs. 7.5k reads). After bloom removal the median BC is still 0.84, the same as between different people (0.83), with similar richness and bloom fraction. This looks like a sample mix-up or different material, not a split run. Merging would blend two different profiles.
  - Merging would rescue only 13 samples above 1,250 reads. There is no sign of split runs (two partial runs adding up).
  - Split-run check: in the 201 similar pairs, the larger prep alone has a median of 19,396 reads (typical single-prep depth is 15,054) and the sum about 31,000. Each prep is a full run, so these are re-sequencings, not split runs.
  - [source: ENA run metadata, PRJEB11419 filereport, 2026-11-25] ENA lists every amplicon run with its Qiita prep-template ID (`qiita_ptid_…`). The redbiom prefixes (e.g. 129190) are Qiita processing IDs, not prep templates; the mapping below is inferred from sample overlap.
    - Identical pair 129742+131944: 373 of 385 samples have **only one** amplicon run in ENA (prep template 2603). This confirms one sequencing run stored twice in redbiom.
    - Contradicting pair 129190+133649: every sample has two real MiSeq runs in prep templates 2201 and 2253 (public 2017-02-17 / 2017-02-18), with the identical protocol text ("515fbc, 806r amplification of 16SrRNA V4"). ENA does not explain why the profiles differ.
    - Re-sequenced pair 128554+129190: 3–4 ENA runs per sample (prep templates 2201, 2253, 2363, 1894).
    - Qiita's public download returned an error (HTTP 422) for prep information, so run/plate/library IDs were not checked. **Open:** the ~230 samples with contradicting preps (pair 129190+133649). Options: exclude them, or check which prep matches the same subject's other samples.

## D8 Minimum read depth per sample

**Status:** decided (2026-11-25, revised): at least **1,250** reads after bloom removal (`MIN_READS` in `shared/features/process.py`). This is a minimum depth only; rarefying is a separate question (D10).

- [source] McDonald et al. 2018 (PMC5954204, full text checked 2026-11-25):
  - "at least 1,250 16S sequences/sample"
  - "A single fecal sample was selected for each participant with at least one fecal sample that amplified to 1,250 sequences per sample"
  - Bloom removal comes first: "removing exact sOTUs from the data set prior to rarefaction".
  - Same dataset, same order (blooms, then depth) and a downstream-analysis purpose.
- Why not 1,000 citing Amir et al. 2017: their notebook filters **raw** tables (> 1,000 reads, `load_studies(depth=1000)`) **before** the blooms were known, as QC for identifying blooms. The storage studies in the same notebook used 2,500. It is not a recommendation for downstream analyses.
- [own check, 2026-11-25] 866 of 24,737 samples are dropped (23,871 kept). ICW depression cohort: 186 cases and 4,588 controls (with 1,000 it was 188 / 4,612).

## D9 Samples dominated by blooms

**Status:** open

- [own check, 2026-11-24] Per-sample bloom fraction (top 10): median 2.7%, but 5,241 samples are above 50% and 565 above 90%. After removal, these keep a small remaining community. [unverified] Transit growth may also have changed the non-bloom taxa, so removing the bloom ASVs may not fully correct these samples.
- [own check, exploratory] In the ICW depression cohort, the median bloom fraction is 0.8% for cases and 2.8% for controls (Mann-Whitney p = 0.049). The share of samples above 50% is similar: 17% vs. 18%. This is a small difference, but bloom fraction could act as a confounder.
- Options: (a) keep everything and report bloom fraction, (b) exclude samples above a cutoff, (c) use bloom fraction as a covariate or in a sensitivity analysis.

## D10 Normalizing read depth (rarefy or not)

**Status:** open. Depends on the network method (D11).

- Read depth varies about 20-fold between typical samples (median ~12k) and one deep run (prep 127418, median ~241k reads, 314 samples) [own check].
- [source, title/DOI checked] Against rarefying: McMurdie & Holmes (2014). Waste Not, Want Not: Why Rarefying Microbiome Data Is Inadmissible. _PLoS Comput Biol_. https://doi.org/10.1371/journal.pcbi.1003531. Not read in full yet; its argument is mainly about **differential abundance** testing.
- [source, title/DOI checked] For rarefying:
  - Schloss (2024). Rarefaction is currently the best approach to control for uneven sequencing effort in amplicon sequence analyses. _mSphere_. https://doi.org/10.1128/msphere.00354-23
  - Weiss et al. (2017). Normalization and microbial differential abundance strategies depend upon data characteristics. _Microbiome_. https://doi.org/10.1186/s40168-017-0237-y
  - Neither read yet.
- [unverified] Compositional network methods (SparCC, SPIEC-EASI) work on log-ratio-transformed counts and are meant to handle depth differences themselves, so rarefying may be unnecessary for them. Check in the method papers or the NetCoMi docs.

## D11 Network inference method

**Status:** decided (2026-11-25): **NetCoMi** in a separate R env (`envs/netcomi.yml`, env `agp-netcomi`) with **SPIEC-EASI (MB)** as the inference method. SparCC may be added later as a check method. The sample-size experiment (D7) runs at **ASV level** first.

- [source] Liu et al. (2023), iMeta (PMC10989802, read 2026-11-17 via full-text fetch):
  - "no standards for network approach selection are available in microbial ecology", and "it is important to combine multiple network approaches to improve the robustness of the edge finding". → Plan at least two inference methods, or a primary method plus a second one as a check.
  - Edges "are not recommended to be interpreted as microbial interactions for the cross-sectional data". → Phrase results as co-occurrence/association, not interaction.
  - Comparison toolbox: node/edge overlap, global topology, node roles (within-module Zi > 2.5, among-module Pi > 0.62), phylogenetic distance of linked node pairs, module–covariate correlation. → A menu for D7 and the main comparison.
  - Data handling (rarefaction, sparse filtering, parameters) is deliberately left out. → Covered by our own decisions (D8, D10, prevalence filter).
  - Tools are R (microeco, meconetcomp). NetCoMi is also R. → Practical question: run R for the network step, or use Python implementations.

**Literature search 2026-11-25.** Full texts read via Europe PMC unless noted.

- **Kurtz et al. (2015).** Sparse and Compositionally Robust Inference of Microbial Ecological Networks (SPIEC-EASI). _PLoS Comput Biol_. https://doi.org/10.1371/journal.pcbi.1004226
  - Method: CLR, then neighborhood selection (MB) or graphical lasso (GL); sparsity chosen by StARS.
  - Benchmark modeled on **AGP data**: ASVs/OTUs kept if present in ≥ 37% of samples (p = 205), samples dropped below the 1st depth quartile; n = 34, 68, 102, 1360.
  - Results: "the performance of all methods improves with increasing sample size". Only at n = 1360 is S-E(MB) clearly best. "For smaller sample sizes n < 1360, no method dominates", and for cluster networks the other methods do better at small n.
  - On real AGP data, SPIEC-EASI gave "more consistent and sparser" networks than SparCC and CCREPE.
  - Depth normalization in their simulation: scaling to a common depth, described as "preferable to rarefaction".
- **Hirano & Takemoto (2019).** Difficulty in inferring microbial community structure based on co-occurrence network approaches. _BMC Bioinformatics_. https://doi.org/10.1186/s12859-019-2915-1
  - Simulation with generalized Lotka–Volterra dynamics, 50–100 species, 300 samples.
  - Compositional methods (SparCC, SPIEC-EASI) were "almost equal to or less than" classical methods such as Pearson. CCLasso and SPIEC-EASI were better than SparCC.
  - Performance was "almost independent of sample number when it exceeds 200 in most methods".
  - Conclusion: compositional methods are "less useful in inferring microbial ecological networks than previously thought".
- **Röttjers & Faust (2018).** From hairballs to hypotheses. _FEMS Microbiol Rev_. https://doi.org/10.1093/femsre/fuy030
  - "a prevalence filter that removes rare taxa is unavoidable"; "there is not yet any guideline available on how to optimally set the prevalence filter". A prevalence filter has less impact on structure than an abundance filter.
  - Agglomerating to higher ranks filters noise from phylogenetic similarity, but can "dilute" lower-level interactions.
  - Tool predictions "rarely overlap"; they "doubt whether an ensemble approach incorporating multiple tools will increase the accuracy of hub species inference". This contrasts with Liu et al.'s advice to combine methods.
  - "We cannot recommend a standard parameter set." Networks "are best considered as a generator of new hypotheses rather than a solid conclusion."
- **Matchado et al. (2021).** Network analysis methods for studying microbial communities: a mini review. _CSBJ_. https://doi.org/10.1016/j.csbj.2021.05.001
  - Compositionality is usually handled by CLR.
  - Differential networks: MDiNE, or NetCoMi (permutation tests, Fisher's z, discordant method).
  - "16S rRNA amplicon sequencing method provides reliable taxonomic resolution up to genus level"; to cope with zeros and the sample/feature ratio, "relative abundances are often grouped on a higher taxonomic level".
- **Peschel et al. (2021).** NetCoMi. _Brief Bioinform_. https://doi.org/10.1093/bib/bbaa290 (read via publisher site; supplement not read)
  - Implements Pearson, Spearman, bicor, SparCC, CCLasso, CCREPE, propr, SPRING, SPIEC-EASI and gCoda. No default method; "there is no general consensus in the community about the 'right' way".
  - Normalization options include rarefy, clr and VST; it cites Badri et al. that clr/VST give estimates "more consistent across different sample sizes".
  - Comparison via `netCompare()`: global properties, centralities, hub Jaccard index, adjusted Rand index of clusterings, all with permutation tests; differential associations.
  - Sample size: "Since statistical power depends on sample size, the sparsified structure of a network will likely depend on" n, and this relationship is "currently elusive". The example uses genera (top 100 by frequency).
  - R only. [own check] `r-netcomi` 1.2.0 and `r-spieceasi` 1.1.1 are on bioconda. Python only has FastSpar (SparCC, bioconda CLI) and `gglasso`; no NetCoMi or SPIEC-EASI equivalent.
- **Weiss et al. (2016)**, _ISME J_: only the methods section was readable. Not used until the results are read.

**Proposal (my synthesis, to confirm):**

1. Framework: NetCoMi in a separate R conda env. It covers inference and the group comparison with permutation tests; rebuilding this in Python would be a lot of work.
2. Primary method: SPIEC-EASI (MB). It reduces indirect edges, is benchmarked on AGP-like data and was the most consistent on AGP. Caveat: at n of a few hundred, no method dominates.
3. Second method: one correlation-based compositional method (CCLasso, better than SparCC per Hirano; or SparCC as the most widely used). Used as a **robustness check** ("do the conclusions hold?"), not merged into a consensus network (Röttjers & Faust).
4. Keep nodes moderate (≈100–200) relative to n ≈ 186 cases via a prevalence filter. The threshold has no guideline: report it and vary it.
5. Normalization: CLR inside the method, no rarefying (feeds D10).

## D12 One sample per subject in network cohorts

**Status:** proposed (2026-11-25), implemented in `icw/network_input.py`

- [own check] The ICW depression cohort contains repeated samples of the same person: 186 case samples from 166 subjects, and 4,588 control samples from 3,932 subjects (after D8).
- [my judgment] Repeated samples of one person are not independent and would inflate co-occurrence (that person's taxa appear together several times). Keep one sample per subject.
- Selection is random (seed 42, `shared.cohorts.one_sample_per_subject`), as in `fp/train.py`. The alternative is the sample with the most reads, but that may favor the deep run (prep 127418).
- Open question: should this move into `icw/cohorts.py`, so the cohort files themselves contain one sample per subject?

## D7 Equal group sizes when comparing networks

**Status:** proposed

- Scripts since 2026-12-03: `icw/networks/correlation.py` and `spiec_easi.R` build the networks, `compare.py` compares them. They replace `sample_size.R` and `summarize_sample_size.R`, which are mentioned below. The results from 2026-11-25 were deleted.
- 20 control groups [my judgment, no source]: 3,896 controls allow at most 23 groups of 166 without shared people. 20 groups give 190 pairs for estimating the noise.

- [unverified] Edge detection depends on sample size, so controls should be subsampled to the number of cases (possibly repeatedly). This needs a source.
- Planned check (2026-11-25): build networks from several random subsamples of ~190 controls (= number of cases) and compare them with the full-control network **and with each other**. The variation between same-sized subsamples is the noise floor: a case vs. control difference only counts if it is larger than that.
- Implementation (2026-11-25): `icw/network_input.py` → `icw/networks/sample_size.R`.
  - Setup: 140 ASVs (pooled prevalence ≥ 30%, provisional), one sample per subject (D12), SPIEC-EASI MB (nlambda 20, StARS with 20 subsamples), seed 42.
  - Networks: all 3,932 controls, plus 10 random subsamples of 166 controls (= number of cases).
  - Measures: edge-set Jaccard (subsample vs. full, subsample vs. subsample), number of edges, density, modularity, clustering coefficient.
  - Case networks are deliberately not built yet, so the design is fixed before case results are seen.
  - [source] Literature context: the relationship between n and network structure is "currently elusive" (Peschel et al. 2021); Kurtz et al. (2015) found recovery improves with n up to 1,360.
- **Result (2026-11-25, own check, `results/icw/sample_size/depression/`):**
  - Full controls (n = 3,932): 204 edges, density 0.021, modularity 0.62, clustering 0.50.
  - 166-control subsamples: 86–137 edges, density 0.009–0.014, modularity 0.67–0.75, clustering 0.23–0.34. **Global properties shift systematically with n.** A 166-sample network is sparser, more modular and less clustered than the full one, just from sample size.
  - Edge overlap: subsample vs. full Jaccard 0.27–0.34. A subsample recovers ~35% of the full-network edges, and ~66% of its own edges are also in the full network.
  - **Noise floor:** two random 166-control networks share Jaccard 0.18–0.30 (mean 0.23). Of all subsample edges, 310 appear in only 1 of 10 subsamples, and 8 appear in all 10.
  - Edge stability follows strength: full-network edges found in 8–10 subsamples have median |weight| 0.139; those found in none have 0.004.
  - **Conclusion:** comparing the case network (n = 166) with the full control network would confound disease with sample size. Compare cases against size-matched control subsamples. Edge-level differences at n = 166 are mostly noise unless an edge is stable across resamples.
  - Caveats: only 10 subsamples, one prevalence threshold (30%), ASV level, StARS defaults.
- **Genus vs. ASV (2026-11-25, own check, identical control subsamples for both levels, GG2 2024.09):**

  |                                                         | genus (123 nodes)         | ASV (140 nodes)           |
  | ------------------------------------------------------- | ------------------------- | ------------------------- |
  | full network: edges / density / modularity / clustering | 208 / 0.028 / 0.63 / 0.38 | 204 / 0.021 / 0.62 / 0.50 |
  | subsamples: edges (range)                               | 57–169                    | 86–137                    |
  | subsamples: modularity / clustering                     | 0.66–0.82 / 0.20–0.34     | 0.67–0.75 / 0.23–0.34     |
  | Jaccard subsample vs. full (mean)                       | 0.31                      | 0.30                      |
  | **Jaccard subsample vs. subsample (mean, noise floor)** | **0.24**                  | **0.23**                  |
  | subsample edges also in full network                    | 73%                       | 66%                       |
  | edges in ≥ 8 of 10 subsamples / in only 1               | 27 / 249                  | 29 / 310                  |
  | runtime per network                                     | ~5 min                    | ~2 min                    |
  - The ASV rerun reproduced the earlier ASV numbers exactly (same seed and subsamples).
  - **Genus does not lower the noise floor meaningfully** (0.24 vs. 0.23). Slightly more of its subsample edges are "real" (73% vs. 66% in the full network) and fewer appear only once, but its edge counts vary more. Sparsity was not the limiting factor; sample size (n = 166) is.
  - The choice of level (D4) can therefore rest on interpretability and cross-cohort comparability (favoring genus), not on network stability.

- [source] The NetCoMi network-comparison vignette (`vignettes/net_comparison.Rmd`, AGP data split by seasonal allergies) equalizes group sizes: "We filter the 121 samples (sample size of the smaller group) with highest frequency to make the sample sizes equal and thus ensure comparability."

**Prior network comparisons with AGP data** (Europe PMC search 2026-11-25, not exhaustive):

- Unraveling microbial signatures in the comorbidity of autoimmune diseases and depression. _BMC Microbiol_ (2026). https://doi.org/10.1186/s12866-026-05223-0 (PMC13455334). **Closest to ICW.**
  - AGP; autoimmune disease with or without depression vs. healthy controls; 1:1:1 propensity-matched (115 / 120 / 109); IBD subgroup 25 / 30 / 20.
  - Networks: plain correlations (P < 0.05, |r| ≥ 0.3), species and genus level, compared only descriptively (Cytoscape). No compositional method and no statistical network comparison.
  - The authors call the findings "exploratory" and ask for "further validation in independent cohorts with larger sample sizes".
- rCCLasso. _Front Cell Infect Microbiol_ (2026). https://doi.org/10.3389/fcimb.2026.1828471 (PMC13526604).
  - Over 4,000 healthy AGP adults in 7 age groups "with approximately balanced sample sizes".
  - "less than 10% of microbial edges were consistently detected across all age groups, while roughly 50% of edges were either never observed or appeared in only a single age group". They read this as age effects, but it matches our sampling noise floor.
- SOHPIE-DNA. _BMC Bioinformatics_ (2024). https://doi.org/10.1186/s12859-024-05689-7: differential connectivity, migraineurs vs. non-migraineurs, on the small SpiecEasi AGP subset (138 taxa). Methods demonstration only.
- Kurtz et al. (2015): one AGP network, no group comparison.

## D13 Control definition and prevalence filter for case-vs-control networks

**Status:** prevalence filter decided (2026-12-01). **Control definition is wrong, see D15.**

- **Controls = explicit "false" only.** Previously, missing answers to `mental_illness_type_depression` counted as controls.
  - [own check] In the old cohort, missing answers were 991 samples / 365 subjects, but only 36 of the 3,932 controls in the network input. Dropping them costs almost nothing.
  - [my judgment] "Answered no depression" is a clean definition. "Did not answer" can include undiagnosed or non-disclosing people.
  - New depression network input: 166 cases, 3,896 controls (one sample per subject; no subject is in both groups).
  - Not changed: in the base filter (`no_other_conditions`), missing answers in the 26 other condition columns still count as "no condition".
- **Prevalence filter per group.** Keep a feature if it reaches the threshold in **either** group (cases or controls). Previously the filter used the pooled cohort.
  - [my reasoning] With 166 cases vs. ~3,900 controls, pooled prevalence is ~96% controls. Taxa common only in cases could be dropped before the comparison.
  - [own check] At 30%: genus 131 features (was 123), of which 8 pass only in cases and 6 only in controls. ASV 163 (was 140), of which 25 pass only in cases and 10 only in controls.
  - Caveat [my reasoning]: case prevalence is estimated from 166 samples, so some features pass in cases by chance near the threshold. The threshold itself stays provisional (D11) and will be varied (e.g. 20/30/50%).
- Signed edge comparison: from 2026-12-01, the Jaccard index and edge stability in `summarize_sample_size.R` count an edge as shared only with the same sign. [own check] In the 2026-11-25 runs, no edge appeared with both signs, so the values did not change.
- Consequence: the D7 sample-size results (2026-11-25) used the old controls and nodes. Rerun for ASV on 2026-12-03 with 20 groups without shared people; results in D14.

## D14 Method for comparing networks

**Note (2026-12-03):** all numbers below use the controls of D13, which are wrong (D15). They must be recalculated once the control definition is corrected.

**Status:** proposed (2026-12-02)

**Proposal:** compare fully connected networks (Pearson correlation on CLR-transformed ASV counts, prevalence ≥ 30%) by correlating their edge weights. This needs no λ, StARS target or edge cutoff (suggested by the professor). SPIEC-EASI (D11) stays as a secondary analysis, compared with the same metric instead of Jaccard.

**Why a prevalence filter is still needed:**

CLR requires replacing zeros with a pseudocount. Zeros carry little information about abundance, and shared zeros can create artificial correlations. The prevalence filter removes genera that consist mostly of zeros, so that fewer values have to be replaced and each correlation rests on enough real observations.

- Precision: at ≥ 30%, a genus can still be up to 70% zeros.

**Why Pearson and not Spearman for building the network:**

After CLR, all zeros of a person get the same value, and these values have nearly the same order across people for every ASV. Spearman ranks them and turns this order into artificially high correlations between ASVs that are mostly absent. Pearson uses the values, so the zeros weigh less.

- [own check, `icw/networks/check_choices.py`, 3,896 controls, "either group" filter]
  - _r groups_: correlation of edge weights between two groups of 166 controls (mean over all pairs of 20 groups without shared people). High = reproducible.
  - _r shuffled_: correlation of the real edge weights with those after shuffling every ASV between people. This removes real associations but keeps the zeros. High = artifact.

  | Filter    | ASVs    | Zeros   | Method      | r groups | r shuffled |
  | --------- | ------- | ------- | ----------- | -------- | ---------- |
  | ≥ 10%     | 489     | 75%     | Pearson     | 0.53     | 0.07       |
  |           |         |         | Spearman    | 0.89     | 0.92       |
  | **≥ 30%** | **163** | **51%** | **Pearson** | **0.59** | **0.05**   |
  |           |         |         | Spearman    | 0.67     | 0.53       |
  | ≥ 50%     | 92      | 39%     | Pearson     | 0.57     | 0.06       |
  |           |         |         | Spearman    | 0.59     | 0.18       |
  - Pearson: Spearman looks more reproducible (r groups), but its shuffled network still resembles the real one, even at ≥ 50% (0.18).
  - Threshold: with Pearson, r groups is highest at 30%. 50% loses 71 ASVs without improving it. _r shuffled_ is low at all three. (_r shuffled_ comes from one random shuffle and varies by about ±0.02 with the seed.)
  - Limitation: Pearson is not free of artifacts. Shuffling only between people with similar read depth gave 0.39 at genus level, ≥ 30% (one-off check, not repeated for ASVs), so read depth should be balanced between the groups.

**Pseudocount: 1** (decided 2026-12-03)

We added a pseudocount of 1 before the CLR transformation. Because a zero can reflect either true absence or insufficient sequencing depth, we avoided very small pseudocounts, which would give these uncertain values a disproportionate influence on the correlations. Using 0.5 instead gave nearly identical edge weights in the controls (r = 0.996).

- [own check, `check_choices.py`, Pearson, ≥ 30%] ASVs, 0.5 vs. 1: r = 0.996, edge weights differ by 0.006 on average (largest 0.074). 0.1 vs. 1: r = 0.98, 0.015 on average (largest 0.162).
- [own check, package source] SPIEC-EASI also adds 1 internally. CCLasso uses 0.5 by default, so 0.5 is equally defensible.
- [own check, one-off script, genus level] Trade-off: with 0.000001, r between groups falls from 0.72 to 0.62, but the read-depth artifact also falls (0.39 to 0.23).
- [own check, one-off script, genus level] Zeros in common genera have a large influence on Pearson. Among the 16 genera present in ≥ 90% of controls, people lacking both genera of a pair (1.3% on average) raise r by 0.05 on average at pseudocount 1, 0.06 at 0.5 and 0.09 at 0.01. This favors 1.
  - 69% of these double zeros come from 111 people (2.8%) who lack ≥ 6 of the 16 genera. Their samples are shallow and species-poor, which can be biological or technical.
  - They stay in the main analysis. Robustness check: repeat without them, with the same rule for both groups (controls only: the network correlates 0.995 with the original).
- Limitation: 1 read is a different relative abundance at each read depth, so depth should be balanced between the groups.

**Alternatives without a pseudocount** (considered 2026-12-03, proposal: keep CLR + 1)

[own check, one-off script, 163 ASVs, current controls (D15), 20 groups of 166; "presence" = similarity to a network built only from present/absent]

| Method                                     | r groups | r shuffled | r shuffled within similar depth | Like CLR + 1 | Like presence |
| ------------------------------------------ | -------- | ---------- | ------------------------------- | ------------ | ------------- |
| **CLR + 1, Pearson**                       | 0.59     | 0.04       | 0.41                            | 1.00         | 0.59          |
| Modified CLR (mclr), Pearson               | 0.65     | 0.01       | 0.49                            | 0.65         | 0.97          |
| mclr, latent correlation (as in SPRING)    | 0.67     | 0.02       | 0.47                            | 0.67         | 0.93          |
| Observed values only (robust CLR), Pearson | 0.20     | 0.01       | 0.19                            | 0.67         | 0.40          |

- mclr keeps zeros at 0 and shifts all observed values above them. The network then mostly shows which ASVs occur together, not how their abundances change together.
- It does not reduce the read-depth artifact: deeper samples contain more ASVs, whatever value a zero gets.
- Using only people who have both ASVs leaves too few people per pair in groups of 166.
- Sources to check before citing [from memory]: mclr and SPRING: Yoon, Gaynanova & Müller 2019, _Front Genet_; robust CLR: Martino et al. 2019, _mSystems_.

**Metric for comparing two networks** (decided 2026-12-03: **Pearson of the edge weights is the primary metric**, fixed before any case network was built; RMSD is reported alongside. Spearman and Jaccard of the top 50 edges were removed from `compare.py` on 2026-12-03: less reproducible between control groups, see the table)

[own check, 2026-12-03, 163 ASVs, the same 20 control groups of 166 for both methods, mean (range); `icw/networks/compare.py`]

| Group vs. group                               | CLR + Pearson, fully connected | SPIEC-EASI (MB, StARS) |
| --------------------------------------------- | ------------------------------ | ---------------------- |
| Pearson of edge weights                       | 0.59 (0.53–0.63)               | 0.53 (0.38–0.73)       |
| Spearman of edge weights (order of the pairs) | 0.52 (0.46–0.57)               | 0.33 (0.27–0.46)       |
| Signed Jaccard of the top 50 edges            | 0.34 (0.24–0.49)               | 0.23 (0.11–0.33)       |
| RMSD of edge weights                          | 0.115 (0.111–0.121)            | 0.008 (0.005–0.010)    |

| Group vs. all controls (the group is part of them) | CLR + Pearson       | SPIEC-EASI          |
| -------------------------------------------------- | ------------------- | ------------------- |
| Pearson                                            | 0.78 (0.73–0.80)    | 0.71 (0.65–0.76)    |
| Spearman                                           | 0.73 (0.68–0.75)    | 0.46 (0.42–0.50)    |
| Signed Jaccard of the top 50 edges                 | 0.48 (0.37–0.64)    | 0.36 (0.25–0.41)    |
| RMSD                                               | 0.080 (0.078–0.083) | 0.007 (0.006–0.008) |

- SPIEC-EASI: pairs without an edge count as weight 0. The signed Jaccard of all selected edges was 0.20 (0.13–0.30); it is no longer calculated.
- RMSD cannot be compared between the methods: SPIEC-EASI weights are on another scale and ~99% of them are 0. Within one method it also notices if all associations are equally weaker, which the correlations miss.
- Shuffled controls: r = 0.05 (CLR + Pearson) and 0.001 (SPIEC-EASI, 1 edge left). Neither network is mainly an artifact of the zeros.
- The SPIEC-EASI column above used the SpiecEasi default λ grid. It was replaced on 2026-12-09, see "λ grid" below.

**λ grid for SPIEC-EASI** (decided 2026-12-09: `nlambda = 20`, **`lambda.min.ratio = 0.1`** instead of the SpiecEasi default 1e-3; `icw/config.yaml`)

- Problem [own check, 2026-12-09, 163 ASVs, 20 control groups; λ and step are now in `<network>.info.tsv`]: the default grid runs from λ_max to λ_max/1000, so neighbouring steps are ~30% apart. StARS chose step 3 (18 groups) or 4 (2 groups) of 20; steps 5–20 were never used. Instability at the chosen step was 0.011–0.040, at the next denser step already 0.053–0.118. The edge count therefore depended on where the 0.05 limit fell between two steps: 83–280 edges between equally large groups of healthy people.
- Fix: grid from λ_max to λ_max/10 (~11% between steps). [own check, 2026-12-09, same groups]

| SPIEC-EASI, 20 control groups  | Default grid (1e-3) | Finer grid (0.1)             |
| ------------------------------ | ------------------- | ---------------------------- |
| Chosen step                    | 3–4 of 20           | 8–10 of 20 (all_controls 11) |
| Instability at chosen step     | 0.011–0.040         | 0.034–0.050                  |
| Edges per group                | 136 (83–280)        | 260 (206–328)                |
| Edges in all controls          | 230                 | 312                          |
| Pearson group vs. group        | 0.53 (0.38–0.73)    | 0.51 (0.40–0.64)             |
| Pearson group vs. all controls | 0.71 (0.65–0.76)    | 0.71 (0.64–0.75)             |
| RMSD group vs. group           | 0.008 (0.005–0.010) | 0.010 (0.009–0.012)          |
| Shuffled controls              | 1 edge, r = 0.001   | 1 edge, r = 0.001            |
| Time per network               | ~2–5 min            | ~5–20 s                      |

- The finer grid removes most of the edge-count spread caused by the grid and makes every network land just below the 0.05 limit. The similarity between groups barely changes (mean 0.53 → 0.51, narrower range). No network chose the last step, so the grid reaches far enough.
- Still arbitrary: the StARS limit of 0.05. The finer grid only removes the extra arbitrariness of the grid spacing.
- A higher correlation between groups does not prove a better network. Pearson also includes indirect associations, which SPIEC-EASI tries to remove.

**Earlier checks at genus level** [own check, one-off script, 131 genera, 10 control subsamples]: Pearson of edge weights 0.74 (CLR + Pearson) vs. 0.65 (SPIEC-EASI). Using the same λ for all networks gave the same value as StARS at λ ≈ 0.30 (0.65) and lower values for denser networks (0.49 at λ ≈ 0.10).

## D15 Who is a control? (balance of cases and controls)

**Status:** definition and balance decided and implemented (2026-12-15, `icw/cohorts.py`, `icw/network_input.py`)

**Balance decision (2026-12-15)** - simple filters instead of propensity score matching (easier to argue):
- Variables balanced: everything not plausibly caused by depression (sex, age, collection year, country, read depth). BMI is not balanced: it can be a consequence of depression or antidepressants [reasoning, not sourced].
- Collected 2016 or later (cases and controls): the depression question exists only since Dec 2015, so there are no older cases. Removes the old-question controls. Year SMD 0.40 -> 0.04.
- Adults (age >= 18): apart from one 5-year-old, the youngest cases are 18.2, 18.6 and 19.8 years old, so 18 follows the data. A cutoff of 16 was tested: 20 more controls, same 12 groups, age SMD -0.12 vs. -0.13 [own check].
- Sex: every control group has the same number of women, men and unknown sex as the cases (99 / 65 / 2). Female controls limit the number of disjoint groups to 12 (instead of 20).
- Not chosen: exact matching on sex x age x year x country (1-2 groups possible); propensity score matching (10 groups with all |SMD| <= 0.14, but harder to explain) [own check, prototype].
- Result [own check, workflow run 2026-12-15]: 166 cases, 2,698 controls, 12 groups. SMD of the groups together: reads -0.04, age -0.15, BMI 0.31, female 0.00, USA 0.08, UK 0.02, year 0.02. Worst single group up to 0.22 (BMI 0.44): two random groups of 166 differ by ~0.1 by chance. The all_controls network is not sex-matched (female 47% vs. 60%).
- Age stays at -0.15 (controls older): accepted; stratifying by sex x age group would leave ~6 groups.

**Decision (2026-12-15): include all possible cases and controls with an explicit answer**
- Case: `mental_illness_type_depression = true` (survey 2016-) or `mental_illness_type_v2_depression = true` (Microsetta v2).
- Control: an explicit "no": `mental_illness = No`, `mental_illness_v2 = "No, I do not have this condition"`, or the old question `depression_bipolar_schizophrenia = "I do not have this condition"`; and depression not "true" in any version.
- Neither: diagnosed on the old question (depression, bipolar and schizophrenia in one answer); controls who are a case in another sample.
- Base filter: `mental_illness_type_unspecified` removed (no-answer value, see below); v2 mental illness columns added; old question added to the condition columns. Antibiotics: "Year" (last taken 6-12 months ago) is accepted on purpose.
- `collection_timestamp`: 2,074 fecal samples (2021-05 to 2026-10, Microsetta) store Unix time in milliseconds; `collection_date` uses the same format. `shared.cohorts.parse_collection_time` reads both formats.
- Result [own check, 2026-12-15, workflow run]: cohort 193 cases / 4,530 controls (people); in the ASV network data, one sample per person: **167 cases / 3,782 controls** (166 + 1 v2 case; 3,033 from the 2016 survey, 729 from the old question, 20 from v2). Balance: depth, country and age matched; still imbalanced: under 18 (1% vs 10%, SMD -0.43), BMI (0.41), female (0.25), collection year (0.40; 19% of controls before 2016, from the old question).
- Open: v2 asks about generalized anxiety disorder, the 2016 survey does not. 41 of 84 v2 cases (fecal, no recent antibiotics) report anxiety and are excluded by the base filter, while anxiety in 2016-survey cases cannot be seen. Currently affects 1 network case (few v2 samples are in the ASV table).

- [own check] `mental_illness_type_depression = false` does **not** mean "answered no depression". 3,418 of the 3,896 controls (88%) have no answer to the main question `mental_illness`. Most of them were sampled in 2013-2015, when almost nobody in the data has an answer to it. "false" appears to be a filled-in default [inferred from the data, not documented].
- [own check, 2026-12-09, stool samples by collection year] Test of the alternative that the depression checkbox was asked before the main question `mental_illness` was added: in 2013-2015, 4 of 7,601 samples (0.05%) have `mental_illness_type_depression = true`; from 2016 on, 10-20% per year. Among samples without an answer to `mental_illness`, only 7 of about 13,000 (all years) are "true". If the checkbox had been answered in 2013-2015, about 10% "true" would be expected. So "false" for these people is almost certainly an unanswered field, not "no depression".
- [own check] People who did answer "no" between 2016 and 2019 are almost all excluded, because their `mental_illness_type_unspecified` is "true" (12,460 of the 16,195 fecal samples with "no"). The base filter reads this as another mental illness.
- [own check, 2026-12-09, cohort level before depth filtering, people] Control definitions: current ("false") 4,503, 77% before 2016; strict (`mental_illness = No` + depression "false", base filter unchanged, so `unspecified` must not be "true") **795**, 1% before 2016; corrected (as strict, `unspecified = true` allowed) 3,515, 0% before 2016. Cases: 187. Of the "No" answerers, 3,219 have `unspecified = true` and 857 "false". **No case has `unspecified = true`** (all 187 "false"), so the flag looks like a default for "no specific illness ticked" rather than an answer.
- [own check, 2026-12-09, fecal samples with an answer to `mental_illness`] `unspecified` behaves like "no specific type ticked", not like a diagnosis: "No" + no type ticked → `unspecified = true` in 12,460, "false" in 3,549; "Yes" + a type ticked → "true" in only 30 of 3,007; "Yes" + no type ticked → "true" in 131 of 277. Among "No" answerers the flag depends on the year, not on the person: 2016-2019 almost all "true" (e.g. 3,221 of 3,225 in 2016), 2021-2023 almost all "false" (e.g. 1,065 of 1,074 in 2022), 2020 mixed. This points to a change in how the field was exported around 2020. Not documented; the survey versions have not been checked.
- **Survey source code** [biocore/american-gut-web, read 2026-12-15; https://github.com/biocore/american-gut-web]:
  - `amgut/db/patches/0032.sql` (dated Dec 10, 2015) adds question 153 `mental_illness` ("Have you ever been diagnosed mental health illness?", responses Unspecified/Yes/No) and question 154 `mental_illness_type` (MULTIPLE, "Please select which disorder(s) from the following list:", responses **Unspecified**, Depression, Bipolar disorder, PTSD, Schizophrenia, Anorexia nervosa, Bulimia nervosa, Substance abuse). Question 154 is only shown when 153 = "Yes" (`survey_question_triggers (153, 154, 'Yes')`). The same patch retires question 97, `DEPRESSION_BIPOLAR_SCHIZOPHRENIA` ("Old mental health question specific to depression, etc").
  - "Unspecified" is the internal no-answer response: `amgut/lib/data_access/survey.py` hides it from multiple-choice forms (`if v != 'Unspecified'`), and `amgut/lib/util.py` stores it when a question has no response (`resps = {-1}  # unspecified multiple choice` → `survey.unspecified`).
  - So `mental_illness_type_unspecified = true` means "no type selected / question not answered", not "unspecified mental illness". Not read: the old code that exported answers to the Qiita metadata (whether every stored "Unspecified" became "true" is inferred from the data pattern above).
  - Newer Microsetta export [biocore/microsetta-private-api, `repo/metadata_repo/_repo.py`, read via a fetch agent]: if no option of a multiselect is ticked, all options, including Unspecified, become "false". Fits the switch around 2020 (Microsetta survey).
- **Old question `depression_bipolar_schizophrenia`** [own check, 2026-12-15]: answered mainly 2013-2016 (e.g. 2015: 421 medical diagnosis, 145 self-diagnosed, 14 alternative, 2,498 "I do not have this condition"); all of these have `mental_illness_type_depression = false`. In the current controls (4,503 people): 832 "I do not have this condition", **80 with a diagnosis** (61 medical, 18 self, 1 alternative), the rest "not provided". The current control definition therefore includes people who reported depression, bipolar disorder or schizophrenia on the old question. The old question does not separate depression from bipolar disorder and schizophrenia.
- Other AGP studies [searched 2026-12-15]: none found that states how it used `mental_illness_type_*`. Li et al. 2026 (Frontiers in Microbiology, doi 10.3389/fmicb.2026.1891231) took depression labels from GMrepo, not from named AGP columns.
- Consequence: cases are from 2016-2022, 84% of the controls from before 2016. A network difference could reflect collection time, sequencing or country instead of depression.
- **Proposed correction:** control = `mental_illness = no` (and depression not "true"), without the `mental_illness_type_unspecified` criterion for controls. Cases stay the same.
- [own check, one sample per person, `icw/check_balance.py` for the current controls, one-off script for the corrected ones] SMD = difference in standard deviations; rule of thumb: above 0.1 is a relevant imbalance [from memory, needs a source]:

  |                       | Cases (166) | Current controls (3,896) | SMD   | Corrected controls (3,034) | SMD   |
  | --------------------- | ----------- | ------------------------ | ----- | -------------------------- | ----- |
  | Collected before 2016 | 0%          | 84%                      | -3.28 | 0%                         | -0.07 |
  | Country: UK           | 33%         | 7%                       | 0.68  | 33%                        | 0.01  |
  | Country: USA          | 56%         | 84%                      | -0.65 | 52%                        | 0.09  |
  | Reads (log10)         | 4.08 / 4.06 | 4.02                     | 0.15  | 4.08                       | -0.05 |
  | Age                   | 44.4        | 44.1                     | 0.02  | 42.7                       | 0.10  |
  | Under 18              | 1%          | 7%                       | -0.33 | 10%                        | -0.43 |
  | BMI                   | 25.9        | 23.9                     | 0.40  | 23.9                       | 0.42  |
  | Female                | 60%         | 53%                      | 0.14  | 48%                        | 0.25  |

  (Two values for the cases' reads: the random choice of one sample per person differs between the two cohorts.)

- Left after the correction: minors, BMI and sex. Options: adults only, and control groups matched on sex, age and BMI.
- Not checked: antidepressants (no usable column found yet).

## D16 Procedure for balancing cases and controls (every ICW cohort)

**Status:** decided (2026-12-15). Applied first to depression (D15).

**Problem:** a network difference between cases and controls can come from anything in which the two groups differ, not only from the disease. Which variables need balancing, and how, depends on the disease: when its question was asked, the age of its cases, and which variables it can cause. Without a fixed procedure, a new cohort would silently get the depression filters.

**Procedure** (in this order, before any case network is built):
1. **Classify the variables before looking at the data.**
   - Not plausibly caused by the disease: balance. Currently sex, age, collection year, country, read depth.
   - Possibly caused by the disease (e.g. BMI for depression, medication, diet): do not balance; at most a separate analysis. Balancing a consequence of the disease would remove part of the effect being measured [standard confounder reasoning].
   - The classification is disease-specific. Example: BMI is a possible consequence of depression but a cause of type 2 diabetes.
2. **Balance table** of cases vs. all controls: `icw/check_balance.py` (SMD; |SMD| > 0.1 = relevant imbalance, rule of thumb from memory, needs a source).
3. **Simple filters, in a fixed order**, set in the cohort's `balance` settings in `icw/cohorts.py`:
   1. `min_year`: the period in which the disease question existed (survey versions differ, see D15).
   2. `min_age`: the age range of the cases.
   3. `match_sex`: every control group gets the cases' numbers of women, men and unknown sex.
   Each value needs a reason from the data, written as a comment next to it and in the cohort's decision entry.
4. **Check again** (`check_balance.py`, column "SMD groups together"). Accept if |SMD| <= ~0.1; otherwise write down why the rest is accepted. Single groups vary more by chance (~0.1 SMD for two random groups of ~160).
5. **Record** the settings, the balance table and the accepted imbalances in the cohort's decision entry. Only then build the case network.

**Why simple filters and not propensity score matching:** filters are easier to explain and check. Propensity score matching gave slightly better balance for depression (10 groups, all |SMD| <= 0.14) but was considered harder to argue (D15).

**Code:** `icw/network_input.py` stops if a cohort has no complete `balance` settings (`min_year`, `min_age`, `match_sex`; `None` switches a filter off).

## D17 Case-vs-control comparison design

**Status:** decided (2026-12-15), recorded before the first case network was built.

**Question:** is the case network more different from the control network than a group of the same size and sex ratio, but without the disease, would be?

**Design** (`icw/networks/compare.py`):
- **Main comparison:** case network vs. network of all controls. One value per metric (Pearson of edge weights = primary, RMSD alongside; D14).
- **Baseline:** each of the control groups (case size, case sex ratio; D15, D16) vs. the network of all other controls ("rest"). No shared people, so the similarity is not inflated. [own check, 2026-12-15, correlation network, 12 groups] group vs. rest 0.745 (0.719-0.762), group vs. all controls including the group 0.779: the overlap inflated the similarity by ~0.03.
- **Why the rest and not group vs. group:** only one side is noisy (the rest network has ~2,500 people), so the baseline is narrower (relative SD 1.8% vs. 2.8%), and it has the same form as the main comparison (166 people vs. a large control network). Group vs. group (0.58, D7, D14) is no longer reported in `comparison.txt` (removed 2026-12-15).
- **Reference size:** the case comparison uses all controls (2,698), the baseline the rest (~2,532). Not paired, because the effect is negligible: a reference with 166 more people raises the similarity by +0.002 on average (range +0.0004 to +0.0023; baseline SD 0.014) [own check, 2026-12-15]. The bias is conservative (makes the case network look slightly more similar).

**What the baseline covers:** year and age are filtered from all data (D15); sex has the same mismatch (cases and groups 60% women, reference 47%) in baseline and main comparison, so its effect is part of the baseline. **Not covered:** age (SMD -0.15) and BMI (0.28), in which the groups resemble the controls, not the cases. These remain possible explanations and go into the limitations.

**Reporting, no p-value:** the case value, the baseline mean and range, the number of control groups that are less different than the case network, and the distance from the baseline mean in baseline SDs (effect size). Wording: "appears more different than control groups of the same size and sex ratio", not "differs significantly". A permutation test was considered (would give p-values down to 0.001; correlation network ~minutes, SPIEC-EASI ~25 h) and not chosen: criticism of p-value thresholds and simpler to explain.

**Limitations:**
- Only 12 baseline values: a small difference inside their range cannot be told apart from noise.
- The case group is one draw; that it behaves like a random group of its size is an assumption (the same a permutation test would make).
- A lower similarity can also come from a more heterogeneous case group (e.g. medication, subtypes), not only from a different network structure.
- Exploratory next step after a difference: which edges drive it (per-edge differential association with FDR correction), not part of the main claim.

**Fixed before seeing the case result:** metrics, baseline, wording. Not to be changed afterwards (D16).
