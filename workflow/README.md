# Kenya dairy resistome: replication pipeline

This Snakemake workflow re-runs the analysis behind the Kenya dairy resistome manuscript (Onyambu, Bierly et al., draft FO1, September 2024). It goes from raw reads to every statistic and figure in the draft. It replicates the original 2023 to 2024 analysis with the original tool versions and parameters, and adds a few clearly labelled checks for reviewers.

Built 2026-12-07. Nothing outside this folder is modified; existing project files are read only.

## What it does

```
SRA or Roar FASTQ
  -> Trimmomatic (AMR++ v2 settings)
  -> BWA-MEM to bovine genome, keep unmapped reads           (non-host reads)
       -> BWA-MEM to MEGARes v2 -> ResistomeAnalyzer 80%    -> AMR_analytic_matrix.csv
       -> Kraken2 -> Bracken -> kraken-biom                  -> bracken.biom
  -> R: phyloseq -> decontam variants -> alpha/beta tests -> figures
```

Three start points, set by `start_from` in `config/config.yaml`:

| `start_from` | Starts from | Where to run | Time |
|---|---|---|---|
| `amr_matrix` (default) | The existing AMR++ matrix and Bracken BIOM in `7.Data-Analysis/Kenya-AMR/` | Laptop | Minutes |
| `fastq` | Raw FASTQs on Roar Collab (`/storage/group/evk5387/default/07_23_Shotgun/rawreads/psu/`) | Roar Collab | Hours to a day |
| `sra` | SRA BioProject PRJNA1069049 (public 2026-12-08; run accessions in `config/samples.tsv`). The run table is fetched automatically and runs are matched to samples by library name (K1 to K30); `sra_run` in `config/samples.tsv` overrides | Roar Collab | Plus download time |

## Samples

`config/samples.tsv` lists the 26 libraries submitted to SRA: 24 farms (one composite manure sample each), K9 (negative extraction control) and K10 (ZymoBIOMICS positive control). K11, K12, K23 and K30 were sequenced but never submitted or analysed and are left out. Farm metadata are read from `7.Data-Analysis/Kenya-AMR/data/kenya-metadata.xlsx`.

## Two resistome arms

When reads are processed (`start_from: fastq` or `sra`), the resistome is built twice from the same trimmed, host-removed reads:

| Arm | Tools | Role | Outputs |
|---|---|---|---|
| `amrpp_v2` | AMR++ v2 steps re-run as Snakemake rules (commit f8e6f94), MEGARes v2.00, threshold 0 | Replication of the original analysis | `results/03_resistome/`, `results/10_resistome/amrpp_v2/` |
| `amrpp_v4` | AMR++ v4 run as published (Nextflow, tag `v4_manuscript_release`, commit cc211e5), MEGARes v4.00, `--snp Y`, `--min_gene_fraction 0.8` | FINAL ANALYSIS (Erika, 2026-12-16), see below | `results/03_resistome_v4_gf0.8/`, `results/10_resistome/amrpp_v4/` |

### Final analysis (decided 2026-12-16)

- Resistome: AMR++ v4 (tag `v4_manuscript_release`, commit cc211e5) with MEGARes v4.00, run with Nextflow `--pipeline resistome --snp Y --min_gene_fraction 0.8` on the trimmed, host-removed reads. Other alignment filters stay at the v4 defaults: count mode fragment, group-aware Y, `min_query_coverage` 0, `min_identity` 0, `min_mapq` 0. SNP verification uses AmrPlusPlus_SNP commit 8401ce3.
- Gene fraction: an alignment counts toward a gene only when reads cover at least 80% of that gene's length (`alignment_analyzer.py --min-gene-fraction 0.8`). The SNP-confirmed matrix is built from the same filtered counts.
- Counts: the SNP-confirmed matrix (`SNPconfirmed_AMR_0.8gf_0qc_analytic_matrix.csv`). Genes that require SNP confirmation are kept only for reads carrying a confirmed resistance SNP, and are not deleted afterwards.
- Controls: K9 (negative) and K10 (ZymoBIOMICS) are reported first (`00.Claude-Work-Records/final_analysis_v4_2026-12-16/controls_report.md`). decontam (prevalence 0.5, K9 only) is applied only if the controls warrant it; no Zymo-based gene deletion.
- Arm 1 (v2, threshold 0) stays as the replication of the original analysis.

`results/12_arm_comparison/` compares them: per-sample counts, composition at type, class and mechanism level, Shannon and Aitchison agreement, and every statistical test side by side with a flag where the conclusion changes at P = 0.05. Set `amrplusplus_v4.enabled: false` to run arm 1 only. With `start_from: amr_matrix` only arm 1 exists.

## Decontamination variants

The headline composition result depends on decontamination, so the pipeline builds every variant side by side and writes `results/10_resistome/decontam_comparison.tsv`.

| Variant | Origin | Steps |
|---|---|---|
| `none` | Reference | Controls dropped, nothing removed |
| `neg_only` | Sophia Kenney, June 2024 (`SK_repeat/`) | Remove SNP-confirmation genes; decontam prevalence (threshold 0.5) with K9 as negative |
| `neg_zymo` | Stephanie Bierly, Nov 2023 (`scripts/decontam.R`); gives the 757 genes in the draft | decontam prevalence; remove drug genes found in K10 but absent from the expected Zymo resistome; remove SNP-confirmation genes |

`neg_zymo` needs the expected Zymo resistome file `zymo-amr.rds` (set `decontam.zymo_expected_rds`). Until it is found, that variant is skipped. `decontam.primary` records which variant is the main analysis.

## Run it

On a laptop (needs conda or mamba, and Snakemake 8 or newer):

```bash
cd Kenya_AMR/snakemake_replication
snakemake --use-conda --cores 4 -n      # dry run: lists the jobs
snakemake --use-conda --cores 4
```

On Roar Collab, from SRA (the host genome, AMR++ v2 files and SRA run table are downloaded on the login node):

```bash
snakemake --profile profiles/roar --configfile config/roar.yaml -n
snakemake --profile profiles/roar --config start_from=sra
```

The first job, `sra_runinfo`, runs on the login node because compute nodes may lack internet. It writes `results/00_raw/sra_runinfo.csv` and lists every run with its read count, so you can check which libraries are public and whether the reads are raw (spots should match `rawstats.txt`).

## Outputs (`results/`)

| Path | Content |
|---|---|
| `01_qc/`, `02_host/` | Trimming and host-removal statistics (read-level runs only) |
| `03_resistome/all/AMR_analytic_matrix.csv` | AMR++ v2 style count matrix |
| `04_taxonomy/` | Kraken2 reports, Bracken reports, `bracken.biom` |
| `10_resistome/<arm>/raw_ps.rds`, `countmatrix_cleaned.tsv`, `geneinfo.tsv` | Resistome before decontamination |
| `10_resistome/<arm>/<variant>/decontam_ps.rds`, `removed_genes.tsv` | Each decontam variant and what it removed |
| `10_resistome/<arm>/<variant>/stats/stats_summary.tsv` | Every test, labelled `original`, `check` or `sensitivity`, with Bonferroni (n = 6, as in the draft) and BH P values |
| `10_resistome/<arm>/<variant>/stats/composition_percentages.tsv` | Percentages quoted in the text (resistance type, multi-compound classes, metal classes) |
| `10_resistome/<arm>/<variant>/figures/` | Fig 1 heatmap (+ z-scores), Fig 2 alpha/beta, Fig 3 resistance type, Fig 4 multi-compound classes, composition by factor |
| `20_taxonomy/` | Microbiome phyloseq, statistics and figures |
| `99_report/session_info.txt` | R and package versions that ran |
| `logs/` | One log per job |

## Read QC checkpoint (manual approval)

Acceptance criteria and the decision log: [Read QC acceptance criteria](https://claude.ai/artifact/XkvCJpZQQs2iCpDRR8jqxX). Trimming tool: `trimming.tool` in `config/config.yaml` (trimmomatic, the original, or fastp 1.4.0); with `trimming.compare_fastp: true` fastp also runs on every sample and gets its own report, `multiqc_posttrim_fastp.html`.

The pipeline makes FastQC reports for raw and trimmed reads and two MultiQC reports to compare, `multiqc_pretrim.html` (raw reads) and `multiqc_posttrim.html` (trimmed reads plus the Trimmomatic logs), in
`results/05_readqc/`, then stops before host removal. Nothing downstream runs until `config/qc_signoff.yaml` says
`approved: true` with the `trimming_fingerprint` of the current trimming settings (shown in
`results/05_readqc/trimming_fingerprint.txt` and in the stop message). If the report shows trimming is not good
enough, tighten `amrplusplus.trimmomatic` in `config/config.yaml` and rerun: Snakemake retrims, rebuilds the report and
stops again, because the old sign-off no longer matches. Set `readqc.gate: false` only to skip the checkpoint on
purpose.

## Functional profiling (new, optional)

Not part of the original analysis. With `function.enabled: true` (set in `config/roar.yaml`), the pipeline runs
MetaPhlAn 4.1.1 and HUMAnN 3.9 (latest stable; HUMAnN 4 is still alpha) on the same host-removed reads, then:

- regroups UniRef90 gene families to KEGG Orthology (HUMAnN utility mapping) and renames them;
- sums KO copies per million into KEGG reference pathways (`mapNNNNN`) and modules, using KEGG REST link
  tables downloaded and dated at run time (a KO in several pathways counts in each);
- keeps MetaCyc pathway abundance from HUMAnN;
- reports per-sample unmapped and ungrouped shares, since manure-pile communities are poorly covered by
  ChocoPhlAn and UniRef90.

Outputs go to `results/30_function/tables/`. `function_long_with_metadata.tsv` joins every KEGG pathway, module and
MetaCyc value to the farm metadata, ready for covariate comparisons. No tests are run. The databases (about 60 GB)
download once to `function.db_dir`.

## Layout

```
config/config.yaml        every parameter, with ORIGINAL or TO CONFIRM notes
config/samples.tsv        libraries, roles, SRA run accessions
workflow/Snakefile        entry point
workflow/rules/*.smk      download, amrplusplus_v2, taxonomy, resistome_analysis, taxonomy_analysis, report
workflow/scripts/*.R      R steps; each runs on its own with command-line arguments
workflow/envs/*.yaml      conda environments pinned to the original versions
profiles/roar/            SLURM profile for Roar Collab
docs/tool_versions.md     tool and database currency check (Step 3)
docs/validation.md        how pipeline outputs compare with the original outputs
```

## Still to confirm

Confirmed on 2026-12-07 from Stephanie's archived scripts and logs (see `docs/tool_versions.md`): AMR++ revision 057952618f, gene-fraction threshold 0, Kraken2 database and options, Bracken `-l S -t 0`, SLURM account `open`. Still open:

- Which assembly the original `holstein.fa` was. It is not on Roar; the rerun downloads ARS-UCD1.2 (GCF_002263795.1) instead
- Kraken2 and Bracken version numbers
- `zymo-amr.rds`, the expected Zymo resistome used by `neg_zymo`. It predates the Zymo run on Roar (Sep 2024). `decontam.zymo_expected_matrix` builds a stand-in from that run, labelled not original.
