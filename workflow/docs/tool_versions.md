# Tool and database currency check

As of 2026-12-07 (updated the same day with Roar scripts and Stephanie's archived Kenya scripts). "Used" = what the original 2023 to 2024 analysis ran, with the evidence. "Current" = latest release I could confirm today from GitHub releases, Bioconda or NCBI. "Re-interpretation" marks updates that could change numbers the manuscript reports.

## Summary

The analysis can be replicated exactly with its original versions, and the pipeline does that by default. Two updates matter for the science: AMR++ v4 now counts read pairs once instead of twice and recommends Group-level aggregation, and MEGARes has grown from 7,868 to 11,506 accessions. Both would change gene counts and probably composition percentages, so treat them as a deliberate re-analysis, not a silent upgrade. The draft methods also misdescribe the original tools in places (Bowtie2, Q30 and 50 bp trimming), which needs fixing whatever version is kept.

## Read processing and resistome

| Tool / database | Used (evidence) | Current | What changed | Suggestion | Re-interpretation |
|---|---|---|---|---|---|
| AMR++ | v2 (MEGARes v2 IDs, max MEG_7868; `SamDedup_` matrix and per-read counting are v2 outputs). Draft says v2.0. Kenya run (Kenya-AMR.out, started 2023-11-07): `main_AmrPlusPlus_v2.nf`, Nextflow 22.10.5, DSL1, 30 samples. The log's "revision 057952618f" is Nextflow's hash of the local script, not a git commit, and matches no committed version of the script, so Stephanie's copy may have been edited. The pipeline pins repo commit f8e6f94 (2022-11-14, the last commit before the run), whose `megares_modified_database_v2.00.fasta` has exactly 7,868 accessions, as in the Kenya matrix. | v4.0.0, 2026-09-15 ([releases](https://github.com/Microbial-Ecology-Group/AMRplusplus/releases)) | Fragment-level counting (a read pair = 1 hit; v2 counted each mate, which is why most matrix values are even); only primary alignments counted; default gene-fraction threshold 0 with optional coverage filters; Group-level analysis recommended; read deduplication (Clumpify) instead of alignment dedup; SNP confirmation on by default, and SNP-requiring genes with no SNP entry set to zero; ResistomeAnalyzer replaced by AlignmentAnalyzer. | Keep v2 for the submitted analysis; run v4 as a sensitivity check if time allows. | Yes. Counts and gene list change; diversity tests probably robust, composition percentages may shift. |
| MEGARes | v2.00, 7,868 accessions (max MEG ID in matrix). Draft says v2.0, correct. | v4 with 11,506 genes (AMR++ README); v3.0 has 8,733 accessions ([MEGARes 3.0 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC9825433)) | New genes and reorganised ontology (v3: 4 types, 59 classes, 233 mechanisms, 1,448 groups). | Report v2.00 precisely; cite MEGARes 2.0 and AMR++ v2 papers. Re-analysis with v3 or v4 only together with AMR++ update. | Yes, if updated. |
| Trimmomatic | 0.39 era, AMR++ v2 defaults: ILLUMINACLIP nextera 2:30:10:3:TRUE, LEADING:3, TRAILING:3, SLIDINGWINDOW:4:15, MINLEN:36. Non-host reads have min length 36, which matches. | 0.42, 2026-12-03 ([GitHub](https://github.com/usadellab/Trimmomatic/releases)); fastp 1.4.0, 2026-10-07 | Maintenance releases. fastp is faster and the common modern choice. | Keep. Fix the draft: it says Q30 and 50 bp minimum, which the data do not support. | No. |
| Read aligner | BWA-MEM 0.7.17 (AMR++ v2 uses `bwa mem` for host and MEGARes). Draft FO1 says Bowtie2, which is wrong for AMR++ v2. | BWA 0.7.17 is still the stable BWA; bwa-mem2 2.3 is a faster drop-in. Bowtie2 2.5.5, 2026-02-17. | No behaviour change needed. | Keep; correct the methods text. | No. |
| samtools | 1.9 era (`rmdup` used for the dedup matrix) | 1.25 on Bioconda | `rmdup` is deprecated in favour of `markdup`. | Keep for replication; the dedup matrix is not used downstream anyway. | No. |
| bedtools | 2.29 era (`bamtofastq`) | 2.31 | None relevant. | Keep. | No. |
| Bovine host genome | `holstein.fa` (Kenya-AMR.out, BuildHostIndex), a custom file (AMR++ v2's default host is human chr21). Not found on Roar in Dec 2026; assembly unknown. Rerun substitutes ARS-UCD1.2 (GCF_002263795.1), downloaded by the pipeline with an MD5 check. | ARS-UCD2.0 (GCF_002263795.3, 2023) is the current RefSeq reference (NCBI Datasets) | ARS-UCD1.2 to 2.0 is a refined assembly. | Rerun uses ARS-UCD1.2; methods should name it and note the original file is unrecoverable. Low impact on resistome (host reads rarely hit MEGARes), small effect on non-host read counts. | No. |
| SRA download | Not part of the original. | sra-tools 3.4.1 | n/a | Used only when PRJNA1069049 is public. | No. |

## Arm 2: AMR++ v4 and MEGARes v4.00 (added 2026-12-11)

| Item | Pinned | Source checked 2026-12-11 |
|---|---|---|
| AMR++ | Tag `v4_manuscript_release`, commit cc211e5 (2026-10-19), the release accompanying the paper. Earlier `v.4.0.0` = fded607 (2026-09-15); master is 2 commits ahead. | GitHub releases, Microbial-Ecology-Group/AMRplusplus |
| MEGARes | v4.00, `megares_database_v4.00.fasta` with 11,506 sequences, shipped in the pinned AMR++ commit | Counted in the repo |
| SNP tool | Microbial-Ecology-Group/AmrPlusPlus_SNP at 8401ce3. AMR++ v4 clones it at run time; the pipeline pins it with a one-line, logged patch | git ls-remote |
| Paper | Doster E, Young P, Pinnell L, Boucher C, Belk K, Noyes N, Morley P. MEGARes 4.0 and AMR++ 4.0: expanded, flexible resources for comprehensive resistome characterization in high-throughput analysis of metagenomic data. Nucleic Acids Res. 2026. doi:10.1093/nar/gkag1262 | Crossref |
| Settings | AMR++ v4 defaults: fragment counting, group-aware, primary alignments, min gene fraction 0, min query coverage 0. Arm 2 uses the plain matrix and the same SNP-gene removal and decontam as arm 1, so the comparison isolates database and counting changes. | params.config |

## Taxonomy

| Tool / database | Used (evidence) | Current | What changed | Suggestion | Re-interpretation |
|---|---|---|---|---|---|
| Kraken2 | 2.1.x or later (k2report has minimizer columns); exact version not in the logs. Confirmed from Stephanie's `runkrak.sh` (2023-11-15): `--paired --report-minimizer-data --minimum-hit-groups 3`, confidence 0, on AMR++ non-host reads. Classified 9 to 50% of reads per farm library (most 10 to 18%); K10 99.5%. | 2.17.2 stable (2026-09-23); 2.18.0-RC2 in testing ([releases](https://github.com/DerrickWood/kraken2/releases)) | Numbering jumped from 2.1.x to 2.14 and 2.17; read the release notes before mixing versions. | Record version from Roar logs. Use the same version for any rerun. | Only if DB or version changes. |
| Kraken2 database | Confirmed (`runkrak.sh`, `submit-bracken.sh`): Sophia's custom Standard build, 2023-07-16 (`sophia_kenney/kraken_bracken/kraken2/krakendbstandard`, 64 GB hash), libraries archaea, bacteria, human, plasmid, viral only (no fungi, protozoa, UniVec). K1 is 83% unclassified. | Ben Langmead's index collection is rebuilt regularly ([downloads](https://benlangmead.github.io/aws-indexes/k2)) | A larger DB (PlusPF, core_nt) or a cattle-gut MAG catalogue raises classification rates. | Report DB name and date. Consider a confidence threshold (0.1 to 0.2) to cut false positives. | Yes, if changed. |
| Bracken | Version unknown; `submit-bracken.sh` runs `est_abundance.py -k database151mers.kmer_distrib -l S -t 0`. Threshold 0, not the default 10 | 3.1, 2025-02-26 | Minor. | Report version and `-l`, `-t`; rerun with `-t 10` or a minimum-abundance filter as a sensitivity check. | Yes: species richness and alpha diversity depend on it. |
| KrakenTools | `alpha_diversity.py` failed for every sample (scipy missing) and `beta_diversity.py` failed on a path error, so no reported diversity value comes from KrakenTools. `kraken-biom` built the BIOM | 1.2.1, 2025-08-01 | Minor. | Keep. | No. |

## R packages

| Package | Used (draft or code) | Current (Bioconda / CRAN / GitHub) | Note |
|---|---|---|---|
| R | 4.2 era (Bioconductor 3.16) | 4.5.x | The pipeline pins 4.2 for replication. |
| phyloseq | 1.42.0 (draft) | 1.54.2 | Stable API. |
| decontam | 1.18.0 (draft) | 1.30.0 | Prevalence method unchanged; only one negative control limits power either way. |
| vegan | 2.6-4 (draft) | 2.7-5 | With vegan 2.7-2 and microViz 0.12.7 the original seed reproduces F and R2 exactly; P differs slightly (gender 0.54 vs 0.58 in the draft), within Monte Carlo error. |
| microViz | 0.10.7 (draft) | 0.13.2 | Aitchison = Euclidean distance on clr; zeros get a pseudocount of half the smallest non-zero value in the whole table (`microbiome::transform`). Should be stated in methods. |
| microbiome | 1.20 era | 1.32.0 | Used for transforms only. |
| ALDEx2 | Called in gender.R and herdsize-3.R; results not reported | 1.42.0 | Either report it or drop it from the narrative. |
| pheatmap, OTUtable | Heatmap and z-scores | pheatmap current; OTUtable only provides `zscore`, replaced here by `scale()` | No change. |
| Snakemake | Not used originally | 9.27.2, 2026-11-15 | Pipeline requires 8 or newer. |

## Method and parameter flags found while building the pipeline

0. Gene-fraction threshold, CONFIRMED 0 (Stephanie's `amr-submit.sh`, 2023-11-07: `--threshold 0`), not the v2 default of 80. The Kenya matrix detects 7,585 of 7,868 MEGARes v2 accessions (median 3,710 per sample), which only fits a threshold near 0. With 0, a single read touching a gene counts it as present. That inflates gene richness, favours short and multi-compound/metal genes that share regions, and makes decontam and the drug versus metal composition sensitive to spurious hits. The draft methods should state the threshold actually used; consider a 80% sensitivity rerun. Review-critical.

1. `gender.R` tests Observed richness in an interaction model (model P = 0.36); the draft reports this as Shannon (P = 0.43). Shannon ~ gender gives P = 0.77.
2. Shannon is not normal (Shapiro-Wilk P = 0.003), which `education.R` uses to justify Kruskal-Wallis, but gender and herd size use `lm`. The herd-size P = 0.034 becomes 0.064 with Wilcoxon and 0.079 after rarefying.
3. The microbiome objects in `taxonomy/R/` were built with older metadata: herd size is coded as 3 groups (5 or less, 6 to 20, more than 20), not the 3-cow cut used for the resistome, and education levels differ. The pipeline uses the current metadata for both.
4. Bonferroni with n = 6 gives herd size Padj = 0.20; the draft reports 0.18 (0.03 x 6 after rounding).
5. The heatmap row gaps were hard-coded (9, 26, 42), so they break when the gene set changes. The pipeline computes them.
6. `unique()` before aggregating the AMR++ matrix drops duplicated count rows within a gene group. It does not change totals in this dataset (the pipeline reproduces the original count matrix exactly), but it is fragile.

## Confirmed original run (Stephanie's scripts and logs from the Seagate archive, pasted 2026-12-07)

- `amr-submit.sh`: `NXF_VER=22.10.5 nextflow run main_AmrPlusPlus_v2.nf -profile local --reads ".../07_23_Shotgun/rawreads/psu/K*_R{1,2}_001.fastq.gz" --threshold 0 --max-threads 20`; revision 057952618f; SLURM account `open`; host `holstein.fa`; ran 2023-11-07 to 09 on 30 libraries.
- `runkrak.sh`: Kraken2 on non-host reads with Sophia's 2023-07-16 Standard DB, `--paired --minimum-hit-groups 3 --report-minimizer-data`.
- `submit-bracken.sh`: `est_abundance.py -k database151mers.kmer_distrib -l S -t 0`.
- `freqmer-submit.sh`: a Kraken2 pass on all reads pooled (33.2% classified), not a Bracken database build.
- The raw-read folder in `amr-submit.sh` no longer exists on Roar; the reads survive in the Seagate tar.

## Sources

- AMR++ releases and README: https://github.com/Microbial-Ecology-Group/AMRplusplus
- AMR++ v2 parameters: https://github.com/meglab-metagenomics/amrplusplus_v2
- MEGARes and AMR++ v3.0 paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC9825433
- Kraken2 releases: https://github.com/DerrickWood/kraken2/releases
- Bracken releases: https://github.com/jenniferlu717/Bracken/releases
- Trimmomatic releases: https://github.com/usadellab/Trimmomatic/releases
- Snakemake releases: https://github.com/snakemake/snakemake/releases
- Bovine reference genome: NCBI Datasets, taxon 9913
- Package versions: anaconda.org (Bioconda, conda-forge), checked 2026-12-07
