# Kenya dairy resistome: final analysis

Only the steps that go in the paper. The 2023 replication, tool comparisons and other side work are on the `snakemake-replication` branch and in the analysis notebook.

## Steps

| Step | Tool | Settings | Output in `results/` |
|---|---|---|---|
| Raw reads | SRA, PRJNA1069049 | 24 farm libraries, K9 negative control, K10 ZymoBIOMICS positive control; read counts checked | `00_raw` |
| Trimming | fastp 1.4.0 | adapters by pair overlap plus TruSeq and Nextera sequences, 5' Q3, sliding window 4 bases Q15, minimum 36 bp, poly-G | `01_trimmed` |
| Read QC | FastQC 0.12.1, MultiQC 1.29 | one report before trimming, one after | `02_qc` |
| **QC sign-off** | `config/qc_signoff.yaml` | the pipeline stops here unless the current trimming settings are approved | `02_qc/qc_approved.ok` |
| Host removal | BWA-MEM 0.7.19, samtools 1.22.1 | ARS-UCD1.2 (GCF_002263795.1); a pair is removed when either mate aligns with at least the minimum score in `config.yaml` | `03_host_removed` |
| Taxonomy | Kraken2 2.1.3, Bracken 2.9 | Standard database built 2023-07-16, confidence 0, 3 hit groups; species level, read length 151, threshold 0 | `04_taxonomy` |
| Resistome | AMR++ v4 (cc211e5), MEGARes v4.00 | SNP-confirmed counts, gene fraction at least 0.8 | `05_resistome` |
| Read counts | `reads_per_step.py` | read pairs left after each step, per library | `06_summary/reads_per_step.tsv` |
| Controls | `controls_report.R` | gene groups and species in K9 and K10, and what decontam would flag; nothing is removed | `06_summary/controls_report.md` |

All settings are in `config/config.yaml`. Sample-level analysis and figures will be added once the controls have been reviewed.

## Run on Roar Collab

From the repository root, in the `smk9` environment:

```bash
snakemake --profile profiles/roar -n       # lists the jobs, runs nothing
sbatch /storage/group/evk5387/default/kenya-amr-final/profiles/roar/submit.sbatch   # from any folder; runs it; resubmit to continue after a stop
```

Results go to `/scratch/evk5387/kenya-amr-final/results`. Scratch is purged after 30 days unused, so copy `02_qc`, `04_taxonomy`, `05_resistome/*.csv` and `06_summary` to group storage when the run is done.
