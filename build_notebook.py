"""Build the Kenya AMR lab notebook (Jupyter) from the pipeline repositories plus analysis cells.

Usage: python build_notebook.py <final-pipeline checkout> <snakemake-replication checkout>/workflow \
                                <host-removal-test checkout> <data dir> <out.ipynb>
<data dir> holds trimming_comparison_per_sample.tsv and multiqc/ (the three MultiQC reports).
Script and config cells are copied verbatim from the checkouts; only cells starting "# RUN HERE" are executed.
"""
import re
import subprocess
import sys
from pathlib import Path

import nbformat as nbf
from nbclient import NotebookClient

FINAL, REPL, HOSTT, DATA, OUT = (Path(a) for a in sys.argv[1:6])


def commit(repo):
    return subprocess.run(["git", "-C", str(repo), "rev-parse", "--short", "HEAD"],
                          capture_output=True, text=True).stdout.strip()


cells = []


def md(s):
    cells.append(nbf.v4.new_markdown_cell(s.strip("\n")))


def code(s, run=False):
    c = nbf.v4.new_code_cell(s.strip("\n"))
    c.metadata["run_here"] = run
    cells.append(c)


def f(rel, repo=None):
    return ((repo or FINAL) / rel).read_text().rstrip("\n")


def rule(smk, name, repo=None):
    t = ((repo or FINAL) / smk).read_text()
    m = re.search(rf"^rule {name}:\n.*?(?=^rule |\Z)", t, flags=re.S | re.M)
    return m.group(0).rstrip("\n")


def header(smk, repo=None):
    return ((repo or FINAL) / smk).read_text().split("\nrule ", 1)[0].rstrip("\n")


def yaml_block(rel, key, repo=None):
    lines = ((repo or FINAL) / rel).read_text().splitlines()
    out, on = [], False
    for ln in lines:
        if re.match(rf"^{key}:", ln):
            on = True
        elif on and ln and not ln.startswith((" ", "#")):
            break
        if on:
            out.append(ln)
    while out and (out[-1].strip() == "" or out[-1].startswith("# ")):
        out.pop()
    return "\n".join(out)


CF, CR, CH = commit(FINAL), commit(REPL), commit(HOSTT)
GH = "https://github.com/gandalab/Kenya-AMR"
FP_DIR = "/storage/group/evk5387/default/kenya-amr-final"
FP_RES = "/scratch/evk5387/kenya-amr-final/results"

# ================================================================== header
md(f"""
# Kenya Dairy Resistome: Analysis Notebook

Principal Investigator: Erika Ganda

Roar Collab runs: Erika Ganda. Pipeline code and this notebook drafted with Claude and reviewed by Erika.

Edited on: December 18th, 2026

**Purpose: To document, step by step, the final analysis of the Kenya dairy manure shotgun metagenomes (26 libraries: 24 farms, K9 negative extraction control, K10 ZymoBIOMICS positive control), so every number in the paper can be traced to a rule, a setting and a log, and to keep the side analyses that informed each decision in one place.**

*Note: The only files you should be altering are the config files (`config/config.yaml`, `config/qc_signoff.yaml`). Rules and scripts are shown here so you can see exactly what runs, not to be edited.*

| Code | Branch | Commit | Role |
|---|---|---|---|
| Final pipeline | [`final-pipeline`]({GH}/tree/final-pipeline) | `{CF}` | Only the steps in the paper (Steps 0 to 9) |
| Host-removal test | [`host-removal-test`]({GH}/tree/host-removal-test) | `{CH}` | Side analysis C |
| 2023 replication and tool comparisons | [`snakemake-replication`]({GH}/tree/snakemake-replication) | `{CR}` | Side analysis A |
| This notebook | [`lab-notebook`]({GH}/tree/lab-notebook) | | Updated in place; every change is a commit |

*How to read this notebook: script and config cells are copied verbatim from the branches above and are for reference only; they run on Roar, not here. Cells that start with `# RUN HERE` read result files copied back from Roar and build the tables and figures. Results marked **PENDING** are not in yet.*
""")

md("""
## Status at a glance (December 18th, 2026)

| Step | What | Status |
|---|---|---|
| 0 | Environments, repository layout, how to run | Done |
| 1 | Raw reads from SRA (PRJNA1069049) | Done, 26 libraries |
| 2 | Trimming with fastp | Done |
| 3 | Read QC (FastQC + MultiQC before and after trimming) | Done |
| 4 | Read-QC sign-off | **Approved 2026-12-18 (fastp)** |
| 5 | Host removal (ARS-UCD1.2) | Running in the final pipeline (Slurm controller job 58846705, submitted about 12:00 PM 2026-12-18); rule under test (side analysis C) |
| 6 | Taxonomy (Kraken2 + Bracken) | PENDING (same run) |
| 7 | Resistome (AMR++ v4 / MEGARes 4.00, gene fraction 0.8) | PENDING (same run) |
| 8 | Reads kept per step; K9 and K10 controls report | PENDING (same run) |
| 9 | Tool and database versions | Listed |
| A | Side: Trimmomatic vs fastp | Done; decided fastp |
| B | Side: what host removal removes (alignment check) | Done |
| C | Side: current vs stricter host-removal rule | PENDING (Slurm controller job 58847612) |
""")

md("""
## Decision log

| Date | Decision | By | Where |
|---|---|---|---|
| 2026-12-15 | `holstein.fa` (2023 host genome) is unrecoverable; ARS-UCD1.2 (GCF_002263795.1) is the documented substitute. | Erika | Step 5 |
| 2026-12-16 | Final resistome: AMR++ v4 / MEGARes 4.00, SNP-confirmed counts, gene fraction 0.8. Report K9 and K10 first; decontam (K9 only) only if the controls call for it; no Zymo-based or SNP-gene deletion. | Erika | Steps 7, 8 |
| 2026-12-16 | Trimmomatic (AMR++ v2 settings) rejected after MultiQC review: adapter content not cleaned. Try fastp. | Erika | Side A |
| 2026-12-18 | **Read QC approved: fastp 1.4.0 on raw reads.** Nextera adapter removed to below 0.1% in every file (Trimmomatic left 1.2% to 2.3%); fastp loses 0.16 to 0.34 percentage points more pairs. Sign-off fingerprint `8c0da9bb92f7`. | Erika | Step 4, Side A |
| 2026-12-18 | Clean final pipeline with only the paper's steps (branch `final-pipeline`); side work stays in this notebook and on other branches. | Erika | Step 0 |
| 2026-12-18 | Host removal: **keep the current rule (discard a pair on any BWA match) in the final run**, and test a stricter rule (provisional alignment score 60) in parallel. The alignment check showed most removed reads are short chance matches, not cattle DNA. | Erika | Step 5, Sides B and C |
| 2026-12-18 | Every command given for Roar uses absolute paths. | Erika | Step 0 |
| 2026-12-18 | This notebook lives in GitHub (branch `lab-notebook`) and is updated in place, one commit per change. | Erika | |
""")

# ================================================================== step 0
md(f"""
# Step 0 - Repository Structure, Environments and How to Run

The final pipeline is the `final-pipeline` branch of `gandalab/Kenya-AMR`, cloned on Roar at `{FP_DIR}`. Every tool runs in its own pinned conda environment that Snakemake builds on first use and keeps in a shared folder, so reruns reuse it. Snakemake itself runs from a Miniforge environment (`smk9`), because the conda in Roar's `anaconda` module (4.11) is too old for Snakemake 9.

Input:
- The `final-pipeline` branch, cloned at `{FP_DIR}`
- One YAML file per tool environment (`workflow/envs/`)

Output:
- Conda environments in `/storage/group/evk5387/default/kenya-amr-2026/conda-envs` (persistent, not purged with scratch)
- All results in `{FP_RES}`

**Remember: scratch is purged after 30 days unused. When the run is done, copy `02_qc`, `04_taxonomy`, `05_resistome/*.csv` and `06_summary` to group storage.**
""")

code(f"""
# Repository layout: final-pipeline branch, cloned at {FP_DIR}
{FP_DIR}/
│
├── config/
│   ├── config.yaml           # every setting used in the paper                <- EDIT
│   ├── qc_signoff.yaml       # manual read-QC approval (Step 4)              <- EDIT
│   └── samples.tsv           # 26 libraries: role, SRA run, expected read pairs
├── workflow/
│   ├── Snakefile             # entry point
│   ├── rules/                # reads, qc, host, taxonomy, resistome, summary (.smk)
│   ├── envs/                 # one conda YAML per tool
│   ├── scripts/              # reads_per_step.py, controls_report.R
│   └── resources/adapters_truseq_nextera.fa
└── profiles/roar/            # SLURM profile + submit.sbatch

{FP_RES}/
├── 00_raw/            # FASTQ from SRA
├── 01_trimmed/        # fastp JSON and HTML (trimmed reads are temporary)
├── 02_qc/             # FastQC, multiqc_pretrim.html, multiqc_posttrim.html, sign-off
├── 03_host_removed/   # non-host reads, idxstats, pairs kept
├── 04_taxonomy/       # Kraken2, Bracken, bracken.biom
├── 05_resistome/      # AMR++ v4 matrices
├── 06_summary/        # reads_per_step.tsv, controls_report.md
└── logs/              # one log per job
""")

md("### README.md (final-pipeline)")
code(f("README.md"))
md("### Snakefile")
code(f("workflow/Snakefile"))
md("### config.yaml (full file)\n\nThe file you edit. Every setting used in the paper is here.")
code(f("config/config.yaml"))
md("### Shared settings (`rules/common.smk`)")
code(f("workflow/rules/common.smk"))

md("""
### Snakemake controller environment (one time)

Created once on Roar (2026-12-11): Snakemake 9 with the SLURM executor plugin, in Miniforge.
""")
code("""
# One-time setup on a Roar login node
curl -L -o /storage/work/evk5387/Miniforge3-Linux-x86_64.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash /storage/work/evk5387/Miniforge3-Linux-x86_64.sh -b -p /storage/work/evk5387/miniforge3
source /storage/work/evk5387/miniforge3/etc/profile.d/conda.sh
conda create -n smk9 -c conda-forge -c bioconda snakemake snakemake-executor-plugin-slurm -y
""")

md("### Tool environments (`workflow/envs/`)")
for env in ["sra", "fastp", "qc", "host", "kraken", "amrplusplus", "r"]:
    md(f"### {env}.yaml")
    code(f(f"workflow/envs/{env}.yaml"))

md("### SLURM profile (`profiles/roar/config.yaml`)")
code(f("profiles/roar/config.yaml"))
md("### submit.sbatch\n\nRuns Snakemake itself as a small, long job; it submits every rule as its own SLURM job. Works from any folder.")
code(f("profiles/roar/submit.sbatch"))

md("### How to run (absolute paths, from any folder)")
code(f"""
# Update the clone
git -C {FP_DIR} pull

# Dry run: lists every job, runs nothing (Snakemake runs from the repository root)
source /storage/work/evk5387/miniforge3/etc/profile.d/conda.sh && conda activate smk9
cd {FP_DIR} && snakemake --profile {FP_DIR}/profiles/roar -n

# Real run (resubmit the same line to continue after a stop)
sbatch {FP_DIR}/profiles/roar/submit.sbatch

# Follow it
squeue -u evk5387
ls -t /scratch/evk5387/kenya-amr-final/controller_*.out | head -1 | xargs tail -f
""")

# ================================================================== step 1
md("""
# Step 1 - Download the Raw Reads from SRA

The original raw-read folder on Roar no longer exists, so the reads come from SRA BioProject PRJNA1069049 (public since 2026-12-08). Each download is checked twice: read pairs must equal the count in `samples.tsv`, and quality scores must not be constant (SRA Lite reads would silently disable quality trimming).

Input:
- `config/samples.tsv` (26 libraries with SRA run accessions and expected read pairs)

Output:
- `results/00_raw/{sample}_R1.fastq.gz`, `{sample}_R2.fastq.gz`
- `results/logs/sra_download/{sample}.log` (expected vs downloaded read pairs)

*K11, K12, K23 and K30 were sequenced but never submitted to SRA or analysed.*
""")
md("### samples.tsv")
code(f("config/samples.tsv"))
md("### Snakemake rule (`rules/reads.smk`)")
code(rule("workflow/rules/reads.smk", "sra_download"))

# ================================================================== step 2
md("""
# Step 2 - Trimming with fastp

fastp 1.4.0 removes adapters (found from read-pair overlap, plus TruSeq and Nextera sequences given explicitly), poly-G tails, low-quality bases at both ends, and reads shorter than 36 bp. Chosen over Trimmomatic on 2026-12-18 (side analysis A).

Input:
- `results/00_raw/{sample}_R{1,2}.fastq.gz`
- `trimming.fastp` in `config/config.yaml`; `workflow/resources/adapters_truseq_nextera.fa`

Output:
- `results/01_trimmed/{sample}_R{1,2}.fastq.gz` (temporary; deleted once host removal has used them)
- `results/01_trimmed/{sample}.fastp.json` and `.html`

*Changing anything under `trimming.fastp` changes the sign-off fingerprint, and the pipeline stops again at Step 4.*
""")
md("### config.yaml: trimming section")
code(yaml_block("config/config.yaml", "trimming"))
md("### adapters_truseq_nextera.fa")
code(f("workflow/resources/adapters_truseq_nextera.fa"))
md("### Snakemake rule (`rules/reads.smk`)")
code(rule("workflow/rules/reads.smk", "fastp"))

# ================================================================== step 3
md("""
# Step 3 - Read QC Before and After Trimming

FastQC runs on every raw and every trimmed R1 and R2 file, and MultiQC makes two separate reports, one before and one after trimming, so they can be compared side by side (lab standing rule).

Input:
- `results/00_raw/` and `results/01_trimmed/` reads; fastp JSON files

Output:
- `results/02_qc/fastqc/{raw,trimmed}/`
- `results/02_qc/multiqc_pretrim.html` and `multiqc_posttrim.html`
""")
md("### Snakemake rules (`rules/qc.smk`)")
code(rule("workflow/rules/qc.smk", "fastqc"))
code(rule("workflow/rules/qc.smk", "multiqc_pretrim"))
code(rule("workflow/rules/qc.smk", "multiqc_posttrim"))
md("""
### What the reports show

The figures are redrawn from the data embedded in the MultiQC HTML reports (`multiqc/` next to this notebook). MultiQC stores every plot's data inside the HTML as gzip-compressed, base64-encoded JSON, so no screenshots are needed. The reports used here come from the run of 2026-12-16/17 (`snakemake-replication` branch), whose fastp settings are identical to the final pipeline's (same fingerprint, `8c0da9bb92f7`). That run also made a Trimmomatic report, used in side analysis A. *To update: replace the files in `multiqc/` with the final run's `multiqc_pretrim.html` and `multiqc_posttrim.html` (fastp) and rerun these cells.*
""")
code("""
# RUN HERE
# Pull plot data out of MultiQC HTML reports (MultiQC 1.29 embeds it as gzip + base64 JSON)
import re, gzip, base64, json
from pathlib import Path
import pandas as pd

BASE = Path(".")   # folder holding trimming_comparison_per_sample.tsv and the multiqc/ subfolder
# Google Colab: uncomment the next two lines and point BASE at the uploaded folder in Drive
# from google.colab import drive; drive.mount("/content/drive")
# BASE = Path("/content/drive/MyDrive/Shared-Colab-Notebooks/Kenya-AMR")
MQC_DIR = BASE / "multiqc"
REPORTS = {"raw": "multiqc_pretrim.html", "trimmomatic": "multiqc_posttrim.html", "fastp": "multiqc_posttrim_fastp.html"}

def mqc_plotdata(html):
    t = Path(html).read_text()
    blob = re.search(r'id="mqc_compressed_plotdata">([^<]+)<', t).group(1)
    return json.loads(gzip.decompress(base64.b64decode(blob)))

def split_name(name):
    # raw files are K1_R1 / K1_R2; trimmed files are K1.1P / K1.2P
    m = re.match(r"(K\\d+)(?:_R|\\.)([12])P?$", name)
    return m.group(1), "R" + m.group(2)

def lines_long(plot, stage, has_adapter=False):
    rows = []
    for ln in plot["datasets"][0]["lines"]:
        name, adapter = (ln["name"].split(" - ") + [None])[:2] if has_adapter else (ln["name"], None)
        sample, read = split_name(name)
        for x, y in ln["pairs"]:
            rows.append({"stage": stage, "sample": sample, "read": read, "adapter": adapter, "position": x, "value": y})
    return pd.DataFrame(rows)

mqc = {st: mqc_plotdata(MQC_DIR / f) for st, f in REPORTS.items()}
adapt = pd.concat([lines_long(mqc[st]["fastqc_adapter_content_plot"], st, True) for st in mqc])
qual = pd.concat([lines_long(mqc[st]["fastqc_per_base_sequence_quality_plot"], st) for st in mqc])
lendist = pd.concat([lines_long(mqc[st]["fastqc_sequence_length_distribution_plot"], st)
                     for st in mqc if "fastqc_sequence_length_distribution_plot" in mqc[st]])
ADAPTER_LABEL = {"nextera_transposase_sequence": "Nextera transposase", "polyg": "Poly-G", "polya": "Poly-A"}
adapt["adapter"] = adapt["adapter"].map(ADAPTER_LABEL)
for st in mqc:
    a = adapt.query("stage == @st")[["adapter", "sample", "read"]].drop_duplicates()
    counts = {k: int(v) for k, v in a["adapter"].value_counts().items()}
    nfiles = qual.query("stage == @st")[["sample", "read"]].drop_duplicates().shape[0]
    print(f"{st:12s} {nfiles} FastQC files; files with each adapter series shown by MultiQC: {counts}")
""", run=True)


md("#### Figure 1. Adapter content and per-base quality, before trimming and after fastp (52 FastQC files per row: 26 libraries x R1, R2)")
code("""
# RUN HERE
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})
ACOL = dict(zip(["Nextera transposase", "Poly-G", "Poly-A"], cm.viridis([0.05, 0.45, 0.78])))
RCOL = dict(zip(["R1", "R2"], cm.viridis([0.25, 0.7])))
ROWS = {"raw": "Raw reads", "fastp": "After fastp"}

fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), constrained_layout=True)
for (a1, a2), st in zip(axes, ROWS):
    for (smp, rd, ad), g in adapt.query("stage == @st").groupby(["sample", "read", "adapter"]):
        a1.plot(g.position, g.value, color=ACOL[ad], lw=1.6 if smp == "K9" else 0.7,
                alpha=1 if smp == "K9" else 0.6, ls="--" if smp == "K9" else "-")
    a1.set_yscale("symlog", linthresh=1)
    a1.set_yticks([0, 0.5, 1, 3, 10, 30]); a1.set_yticklabels(["0", "0.5", "1", "3", "10", "30"])
    a1.set(ylim=(0, 40), xlabel="Position in read (bp)", ylabel="Cumulative % of reads with adapter",
           title=f"{ROWS[st]}: adapter content")
    a1.grid(axis="y", color="0.9", lw=0.6)
    a2.axhspan(28, 41, color=cm.viridis(0.95), alpha=0.12, lw=0)
    a2.axhspan(20, 28, color=cm.viridis(0.6), alpha=0.10, lw=0)
    for (smp, rd), g in qual.query("stage == @st").groupby(["sample", "read"]):
        a2.plot(g.position, g.value, color=RCOL[rd], lw=0.7, alpha=0.7)
    a2.set(xlabel="Position in read (bp)", ylabel="Mean Phred quality", title=f"{ROWS[st]}: per-base quality", ylim=(20, 40))
for ad, c in ACOL.items():
    axes[0, 0].plot([], [], color=c, label=ad)
axes[0, 0].plot([], [], color="0.3", ls="--", lw=1.6, label="K9 (negative control)")
axes[0, 0].legend(frameon=False, fontsize=8, loc="upper left")
for rd, c in RCOL.items():
    axes[0, 1].plot([], [], color=c, label=rd)
axes[0, 1].legend(frameon=False, fontsize=8, loc="lower left")
fig.savefig("fig1_readqc_raw_fastp.png", dpi=300, facecolor="white")
plt.show()
""", run=True)
md("""
Shaded bands in the quality panels follow FastQC's zones (above Q28 good, Q20 to Q28 reasonable). The adapter axis is linear below 1% and logarithmic above.

- **The adapter is Nextera.** In the raw reads the adapter signal is the Nextera transposase sequence (13.2% to 32.8% of reads by the last position FastQC reports, K9 highest), plus poly-G (1.2% to 4.6%, a two-colour chemistry artifact) and poly-A in R1 (0.3% to 0.9%). The Illumina Universal (TruSeq) adapter stays below 0.1% in every file (MultiQC does not draw adapter series under 0.1%), so the libraries are Nextera-type.
- **After fastp** no Nextera or poly-G series reaches 0.1% in any file. What remains is poly-A in R1 (0.19% to 0.56%), which neither fastp nor Trimmomatic targets.
- **Quality** is high throughout: the lowest mean per-base quality at any position in any file is Q33.96 before trimming and Q34.43 after fastp, with R2 slightly lower toward the 3' end.
""")

# ================================================================== step 4
md(f"""
# Step 4 - Read-QC Sign-off (manual checkpoint)

Nothing downstream runs until the read QC is approved. The rule `qc_gate` stops the pipeline after both MultiQC reports are built. To pass, `config/qc_signoff.yaml` must say `approved: true` **and** carry the fingerprint of the trimming settings now in `config.yaml`. Changing any trimming setting changes the fingerprint, so an old sign-off never carries over.

Acceptance criteria and decision log: [Read QC acceptance criteria (Claude Doc)](https://claude.ai/artifact/XkvCJpZQQs2iCpDRR8jqxX)

Input:
- `results/02_qc/multiqc_pretrim.html`, `multiqc_posttrim.html`, `trimming_fingerprint.txt`
- `config/qc_signoff.yaml`

Output:
- `results/02_qc/qc_approved.ok`, which unlocks host removal

**Approved 2026-12-18 by Erika: fastp 1.4.0 on raw reads, fingerprint `8c0da9bb92f7`** (evidence: Step 3 and side analysis A).
""")
md("### qc_signoff.yaml")
code(f("config/qc_signoff.yaml"))
md("### Snakemake rules (`rules/qc.smk`)")
code(rule("workflow/rules/qc.smk", "trimming_fingerprint"))
code(rule("workflow/rules/qc.smk", "qc_gate"))

# ================================================================== step 5
md("""
# Step 5 - Host Removal

Trimmed pairs are aligned to the cattle genome ARS-UCD1.2 (RefSeq GCF_002263795.1) with BWA-MEM, and a pair is kept only if neither mate aligns (`samtools view -f 12`). ARS-UCD1.2 replaces the 2023 file `holstein.fa`, whose assembly was never recorded and which cannot be recovered (decision 2026-12-15). The genome is downloaded by the pipeline and checked against NCBI's MD5.

Input:
- Trimmed pairs from Step 2
- `host` section of `config/config.yaml`
- `results/02_qc/qc_approved.ok`

Output:
- `results/03_host_removed/{sample}_R{1,2}.fastq.gz` (non-host pairs)
- `results/03_host_removed/{sample}.idxstats.tsv` and `{sample}.pairs_kept.txt`

**Known issue (2026-12-18).** This rule, the same one AMR++ v2 used in 2023, discards a pair on *any* BWA match. It removes about 26% to 55% of reads, and side analysis B shows most of those are short chance matches (mean aligned length 21 bp), not cattle DNA. **Decision (Erika, 2026-12-18): keep the rule as is in the final run, and test a stricter rule in parallel (side analysis C).** If the test changes the results, the rule will be revisited before the paper.
""")
md("### config.yaml: host section")
code(yaml_block("config/config.yaml", "host"))
md("### Snakemake rules (`rules/host.smk`)")
code(rule("workflow/rules/host.smk", "download_host_genome"))
code(rule("workflow/rules/host.smk", "bwa_index_host"))
code(rule("workflow/rules/host.smk", "remove_host"))
md("""
### Results: PENDING (final run, controller job 58846705)

*To add: pairs in, pairs kept and % removed per library, from `06_summary/reads_per_step.tsv`.*
""")

# ================================================================== step 6
md("""
# Step 6 - Taxonomy: Kraken2 and Bracken

Non-host pairs are classified with Kraken2 against the database the 2023 analysis used (Standard build of 2023-07-16: archaea, bacteria, human, plasmid, viral), with confidence 0 and 3 minimum hit groups. Bracken re-estimates species abundance with the 151-mer distribution; the reports are merged into one BIOM file.

Input:
- `results/03_host_removed/{sample}_R{1,2}.fastq.gz`
- `kraken2` and `bracken` sections of `config/config.yaml`

Output:
- `results/04_taxonomy/kraken2/{sample}.k2report`
- `results/04_taxonomy/bracken/`, `breports/`, `bracken.biom`

*Bracken threshold 0 (minimum reads per species) is carried over from 2023 and has not been re-decided; the Bracken default is 10.*
""")
md("### config.yaml: taxonomy sections")
code(yaml_block("config/config.yaml", "kraken2") + "\n" + yaml_block("config/config.yaml", "bracken"))
md("### Snakemake rules (`rules/taxonomy.smk`)")
for r_ in ["kraken2", "bracken", "kraken_biom"]:
    code(rule("workflow/rules/taxonomy.smk", r_))
md("### Results: PENDING (final run)")

# ================================================================== step 7
md("""
# Step 7 - Resistome: AMR++ v4 with MEGARes 4.00

AMR++ v4 (tag `v4_manuscript_release`, commit cc211e5) with MEGARes v4.00 (11,506 sequences), run as published with Nextflow (`--pipeline resistome --snp Y --min_gene_fraction 0.8`) on the host-removed reads. A gene counts only when reads cover at least 80% of its length. Counts come from the SNP-confirmed matrix: genes that need a resistance SNP are kept only for reads carrying one, and are not deleted afterwards. The SNP tool is pinned (AmrPlusPlus_SNP 8401ce3).

Input:
- `results/03_host_removed/{sample}_R{1,2}.fastq.gz`
- `amrplusplus` section of `config/config.yaml`

Output:
- `results/05_resistome/SNPconfirmed_AMR_analytic_matrix.csv` (counts used)
- `results/05_resistome/AMR_analytic_matrix.csv`

*Reference: Doster E, et al. MEGARes 4.0 and AMR++ 4.0. Nucleic Acids Res. 2026. doi:10.1093/nar/gkag1262*
""")
md("### config.yaml: resistome section")
code(yaml_block("config/config.yaml", "amrplusplus"))
md("### Snakemake rules (`rules/resistome.smk`)")
code(header("workflow/rules/resistome.smk"))
code(rule("workflow/rules/resistome.smk", "get_amrplusplus"))
code(rule("workflow/rules/resistome.smk", "amrplusplus"))
md("### Results: PENDING (final run)")

# ================================================================== step 8
md("""
# Step 8 - Reads Kept per Step and the Controls Report

Two descriptive summaries. `reads_per_step.py` counts read pairs left after trimming, host removal, Kraken2 classification and the resistome, per library. `controls_report.R` lists the gene groups and species in K9 (negative) and K10 (ZymoBIOMICS), and what decontam (prevalence method, threshold 0.5, K9 as the only negative) **would** flag. Nothing is removed from the farm counts; whether decontam is applied is decided after the controls are reviewed (decision 2026-12-16).

Input:
- fastp JSON, pairs-kept files, Kraken2 reports, the SNP-confirmed matrix, Bracken files for K9 and K10
- `controls` section of `config/config.yaml`

Output:
- `results/06_summary/reads_per_step.tsv`
- `results/06_summary/controls_report.md`, `resistome_group_counts.tsv`, `negative_control_gene_groups.tsv`, `positive_control_gene_groups.tsv`
""")
md("### config.yaml: controls section")
code(yaml_block("config/config.yaml", "controls"))
md("### Snakemake rules (`rules/summary.smk`)")
code(rule("workflow/rules/summary.smk", "reads_per_step"))
code(rule("workflow/rules/summary.smk", "controls_report"))
md("### reads_per_step.py")
code(f("workflow/scripts/reads_per_step.py"))
md("### controls_report.R")
code(f("workflow/scripts/controls_report.R"))
md("""
### Results: PENDING (final run)

*7a. Controls first: genes and species in K9; K10 against the ZymoBIOMICS standard; what decontam would flag. 7b. Decision on decontam. 7c. Reads kept per step.*
""")

# ================================================================== step 9
md("""
# Step 9 - Tool and Database Versions

| Step | Tool / database | Final pipeline | 2023 analysis |
|---|---|---|---|
| Download | sra-tools / pigz | 3.1.1 / 2.8 | not used (reads on Roar) |
| Trimming | fastp | 1.4.0 | Trimmomatic 0.39 (AMR++ v2) |
| Read QC | FastQC / MultiQC | 0.12.1 / 1.29 | not in the 2023 pipeline |
| Host removal | BWA / samtools | 0.7.19 / 1.22.1 | 0.7.17 / 1.9 (AMR++ v2) |
| Host genome | ARS-UCD1.2, GCF_002263795.1 | substitute | `holstein.fa`, assembly unknown, lost |
| Taxonomy | Kraken2 / Bracken / kraken-biom | 2.1.3 / 2.9 / 1.2.0 | versions not recorded |
| Taxonomy | Kraken2 database | Standard build 2023-07-16 | same |
| Resistome | AMR++ | v4, v4_manuscript_release (cc211e5), Nextflow 25.10 | v2 (Nextflow 22.10.5) |
| Resistome | MEGARes | v4.00 (11,506 sequences) | v2.00 (7,868) |
| Resistome | AmrPlusPlus_SNP | 8401ce3 | not used |
| Resistome | Gene-fraction threshold | 0.8 | 0 |
| Controls | R / phyloseq / decontam | 4.2 / 1.42.0 / 1.18.0 | same |
| Workflow | Snakemake | 9 (Miniforge env `smk9`) | not used |

Currency check with evidence for every tool: [`docs/tool_versions.md`](https://github.com/gandalab/Kenya-AMR/blob/snakemake-replication/workflow/docs/tool_versions.md) on the replication branch.
""")

# ================================================================== side A
md(f"""
# Side Analysis A - Trimming: Trimmomatic vs fastp

*Not part of the final pipeline. Code: `snakemake-replication` branch, commit `{CR}`.*

The 2023 analysis trimmed with AMR++ v2's Trimmomatic step and its `nextera.fa` adapter file. On review of the after-trimming MultiQC report (2026-12-16), Erika rejected it: adapter content was not cleaned. fastp 1.4.0 was run on the same raw reads and the two were compared from the FastQC output the pipeline had already made.

Input:
- FastQC zips for raw, Trimmomatic and fastp reads (`results/05_readqc/fastqc/` of the replication run)
- The three MultiQC reports (`multiqc/` next to this notebook)

Output:
- `trimming_comparison_per_sample.tsv` (from `compare_trimming.py`, run on Roar 2026-12-17)
- Tables and Figures 2 to 4 below

Outcome: **fastp approved 2026-12-18** (Step 4).
""")
md("### Trimmomatic rule (replication branch, `rules/amrplusplus_v2.smk`)")
code(rule("workflow/rules/amrplusplus_v2.smk", "trimmomatic", REPL))
md("### Trimmomatic settings (replication branch `config.yaml`)")
code(yaml_block("config/config.yaml", "amrplusplus", REPL).split("  host:")[0].rstrip())
md("""
### Settings side by side

| Step | Trimmomatic 0.39 | fastp 1.4.0 |
|---|---|---|
| Adapters | ILLUMINACLIP, Nextera only (2:30:10, min length 3, keep both reads) | Detected from pair overlap (30 bp minimum) plus TruSeq R1, TruSeq R2 and Nextera sequences |
| 5' end | LEADING:3 | cut_front, 1 bp window, Q3 |
| 3' end | TRAILING:3, then SLIDINGWINDOW:4:15 | cut_right, 4 bp window, Q15 |
| Poly-G | none | trimmed, minimum 10 Gs |
| Read quality filter | none | drop if more than 40% of bases are below Q15 (default) |
| N filter | none | drop if more than 5 Ns (default) |
| Minimum length | 36 | 36 |
| Unpaired reads | written, not used | discarded |
| Off | none | dedup, base correction, low-complexity filter, average-quality filter |
""")

md("""
### Comparison script (`scripts/compare_trimming.py`)

Reads only the FastQC zips the pipeline already made (no new runs). Per sample and stage: read pairs, % of raw pairs kept, mean and median read length, mean per-read quality, worst-position adapter content and worst-position N content. R1 and R2 are averaged, except adapter and N content, where the worse of the two is kept.
""")
code(f("workflow/scripts/compare_trimming.py", REPL))
code("""
# Run on Roar (2026-12-17, login node, no job needed)
cd /storage/group/evk5387/default/kenya-amr-2026/workflow
python3 workflow/scripts/compare_trimming.py /scratch/evk5387/kenya-amr-2026/results
# writes results/05_readqc/trimming_comparison_per_sample.tsv and _summary.tsv
""")

md("""
### Results

The cells below read `trimming_comparison_per_sample.tsv` (copy it from `results/05_readqc/` on Roar into the same folder as this notebook, or set `DATA_DIR`). The values are the ones `compare_trimming.py` printed on Roar on 2026-12-17. Descriptive only; no statistical tests.
""")
code("""
# RUN HERE
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm

DATA_DIR = BASE   # set in Step 3
per = pd.read_csv(DATA_DIR / "trimming_comparison_per_sample.tsv", sep="\\t")

STAGES = ["raw", "trimmomatic", "fastp"]
per["stage"] = pd.Categorical(per["stage"], STAGES, ordered=True)
per["snum"] = per["sample"].str.lstrip("K").astype(int)
per = per.sort_values(["snum", "stage"]).reset_index(drop=True)

print(f"{per['sample'].nunique()} samples x {per['stage'].nunique()} stages = {len(per)} rows")
print(per.groupby("group", observed=True)["sample"].nunique().to_string())
""", run=True)

md("#### Table 1. Farm libraries (n = 24): median and range at each stage; controls listed separately")
code("""
# RUN HERE
metrics = {"pairs": "Read pairs", "pct_pairs_kept": "% pairs kept", "mean_len": "Mean length (bp)",
           "median_len": "Median length (bp) †", "mean_qual": "Mean read quality",
           "max_adapter_pct": "Worst-position adapter (%)", "max_N_pct": "Worst-position N (%)"}

def fmt(v, m):
    if m == "pairs":
        return f"{v/1e6:.2f} M"
    return f"{v:.2f}"

farm = per[per.group == "farm"]
rows = []
for m, label in metrics.items():
    r = {"Metric": label}
    for s in STAGES:
        x = farm.loc[farm.stage == s, m]
        r[s.capitalize() if s != "trimmomatic" else "Trimmomatic"] = f"{fmt(x.median(), m)} ({fmt(x.min(), m)} to {fmt(x.max(), m)})"
    rows.append(r)
table1 = pd.DataFrame(rows).rename(columns={"Raw": "Raw", "Fastp": "fastp"})
table1.style.hide(axis="index")
""", run=True)

code("""
# RUN HERE
ctrl = per[per.group != "farm"].copy()
ctrl["pairs"] = (ctrl["pairs"] / 1e6).map("{:.3f} M".format)
table2 = ctrl[["sample", "group", "stage", "pairs", "pct_pairs_kept", "mean_len", "mean_qual", "max_adapter_pct"]]
table2.columns = ["Sample", "Role", "Stage", "Read pairs", "% pairs kept", "Mean length (bp)", "Mean quality", "Worst-position adapter (%)"]
table2.style.hide(axis="index").format(precision=2)
""", run=True)

md("""
#### Cross-check against the summary printed on Roar

The medians recomputed here from the per-sample table should equal the summary `compare_trimming.py` printed (farms, median row of each stage).
""")
code("""
# RUN HERE
roar_median = {  # copied from the summary printed on Roar, 2026-12-17
    "raw":         {"pairs": 21867226, "pct_pairs_kept": 100.00, "mean_len": 151.00, "max_adapter_pct": 15.79},
    "trimmomatic": {"pairs": 21422022, "pct_pairs_kept": 98.00,  "mean_len": 141.82, "max_adapter_pct": 1.42},
    "fastp":       {"pairs": 21382398, "pct_pairs_kept": 97.81,  "mean_len": 141.43, "max_adapter_pct": 0.34},
}
for s, d in roar_median.items():
    for m, v in d.items():
        here = farm.loc[farm.stage == s, m].median()
        tol = 1 if m == "pairs" else 0.006
        assert abs(here - v) <= tol, (s, m, here, v)
print("All medians match the Roar summary.")
""", run=True)

md("""
#### Per-sample differences between the two trimmers

fastp minus Trimmomatic, per sample. Negative pair counts mean fastp kept fewer pairs.
""")
code("""
# RUN HERE
w = per.pivot(index="sample", columns="stage", values=["pairs", "pct_pairs_kept", "mean_len", "max_adapter_pct"])
d = pd.DataFrame({
    "Pairs (fastp - Trimmomatic)": w["pairs"]["fastp"] - w["pairs"]["trimmomatic"],
    "% kept (fastp - Trimmomatic)": w["pct_pairs_kept"]["fastp"] - w["pct_pairs_kept"]["trimmomatic"],
    "Mean length (fastp - Trimmomatic)": w["mean_len"]["fastp"] - w["mean_len"]["trimmomatic"],
    "Adapter % ratio (Trimmomatic / fastp)": w["max_adapter_pct"]["trimmomatic"] / w["max_adapter_pct"]["fastp"],
})
d = d.loc[sorted(d.index, key=lambda s: int(s[1:]))]
print("Across all 26 libraries:")
print(d.describe().loc[["min", "50%", "max"]].round(2).to_string())
print()
print("Samples under 0.5% worst-position adapter after fastp:",
      int((w["max_adapter_pct"]["fastp"] < 0.5).sum()), "of", len(w))
print("Samples under 0.5% worst-position adapter after Trimmomatic:",
      int((w["max_adapter_pct"]["trimmomatic"] < 0.5).sum()), "of", len(w))
""", run=True)

md("#### Figure 2. Adapter content (worst position, any type), read pairs kept and mean read length, by sample and stage")
code("""
# RUN HERE
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})
cols = dict(zip(STAGES, cm.viridis([0.05, 0.45, 0.78])))
labels = {"raw": "Raw", "trimmomatic": "Trimmomatic", "fastp": "fastp"}
order = sorted(per["sample"].unique(), key=lambda s: int(s[1:]))
x = np.arange(len(order))
ctrl_idx = [order.index(s) for s in ("K9", "K10")]

fig, axes = plt.subplots(3, 1, figsize=(10, 9), sharex=True, constrained_layout=True)
panels = [("max_adapter_pct", "Worst-position adapter\\ncontent (% of reads)", True),
          ("pct_pairs_kept", "Read pairs kept\\n(% of raw)", False),
          ("mean_len", "Mean read length (bp)", False)]
for ax, (m, ylab, logy) in zip(axes, panels):
    for i in ctrl_idx:
        ax.axvspan(i - 0.45, i + 0.45, color="0.92", zorder=0)
    for j, s in enumerate(STAGES):
        if m == "pct_pairs_kept" and s == "raw":
            continue
        y = per[per.stage == s].set_index("sample").loc[order, m].values
        ax.scatter(x + (j - 1) * 0.22, y, s=22, color=cols[s], label=labels[s], zorder=3,
                   edgecolor="white", linewidth=0.4)
    ax.set_ylabel(ylab)
    if logy:
        ax.set_yscale("log")
        ax.set_yticks([0.1, 0.3, 1, 3, 10, 30])
        ax.set_yticklabels(["0.1", "0.3", "1", "3", "10", "30"])
        ax.axhline(0.5, color="0.5", lw=0.8, ls="--", zorder=1)
        ax.text(len(order) - 0.4, 0.5, "0.5%", va="bottom", ha="right", fontsize=8, color="0.4")
    ax.grid(axis="y", color="0.9", lw=0.6)
axes[0].legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.22))
axes[-1].set_xticks(x)
axes[-1].set_xticklabels(order, rotation=90)
axes[-1].set_xlabel("Library (grey: K9 negative control, K10 ZymoBIOMICS positive control)")
fig.savefig("fig_trimming_comparison.png", dpi=300, facecolor="white")
fig.savefig("fig_trimming_comparison.pdf", facecolor="white")
plt.show()
""", run=True)

md("""
#### What is left after trimming, by adapter type

The "worst-position adapter" column above takes the maximum over every adapter FastQC screens for, including poly-A and poly-G. Split by type, the MultiQC data show what each trimmer actually leaves.
""")
code("""
# RUN HERE
res = (adapt.groupby(["stage", "adapter", "sample", "read"])["value"].max()
            .groupby(["stage", "adapter"]).agg(files="size", min="min", median="median", max="max").round(2))
res = res.reindex(pd.MultiIndex.from_product([STAGES, list(ACOL)], names=["stage", "adapter"]))
res["files"] = res["files"].fillna(0).astype(int)
res.columns = ["FastQC files with series ≥ 0.1%", "Min %", "Median %", "Max %"]
res
""", run=True)

md("#### Figure 3. Adapter content along the read, by stage and adapter type")
code("""
# RUN HERE
fig, axes = plt.subplots(1, 3, figsize=(13, 3.8), sharey=True, constrained_layout=True)
for ax, st in zip(axes, STAGES):
    g0 = adapt.query("stage == @st")
    for (smp, rd, ad), g in g0.groupby(["sample", "read", "adapter"]):
        ax.plot(g.position, g.value, color=ACOL[ad], lw=1.6 if smp == "K9" else 0.7,
                alpha=1 if smp == "K9" else 0.6, ls="--" if smp == "K9" else "-")
    ax.set_yscale("symlog", linthresh=1)
    ax.set_yticks([0, 0.5, 1, 3, 10, 30]); ax.set_yticklabels(["0", "0.5", "1", "3", "10", "30"])
    ax.set_title({"raw": "Raw", "trimmomatic": "Trimmomatic", "fastp": "fastp"}[st])
    ax.set_xlabel("Position in read (bp)")
    ax.grid(axis="y", color="0.9", lw=0.6)
axes[0].set_ylabel("Cumulative % of reads with adapter")
for ad, c in ACOL.items():
    axes[2].plot([], [], color=c, label=ad)
axes[2].plot([], [], color="0.3", ls="--", lw=1.6, label="K9")
axes[2].legend(frameon=False, fontsize=8, loc="upper left")
fig.savefig("fig_adapter_by_stage.png", dpi=300, facecolor="white")
plt.show()
""", run=True)

md("#### Figure 4. Per-base quality and read-length distribution after trimming")
code("""
# RUN HERE
fig, axes = plt.subplots(2, 3, figsize=(13, 7), constrained_layout=True)
for ax, st in zip(axes[0], STAGES):
    ax.axhspan(28, 41, color=cm.viridis(0.95), alpha=0.12, lw=0)
    ax.axhspan(20, 28, color=cm.viridis(0.6), alpha=0.10, lw=0)
    for (smp, rd), g in qual.query("stage == @st").groupby(["sample", "read"]):
        ax.plot(g.position, g.value, color=RCOL[rd], lw=0.7, alpha=0.7)
    ax.set(ylim=(20, 40), title={"raw": "Raw", "trimmomatic": "Trimmomatic", "fastp": "fastp"}[st], xlabel="Position in read (bp)")
axes[0, 0].set_ylabel("Mean Phred quality")
for rd, c in RCOL.items():
    axes[0, 2].plot([], [], color=c, label=rd)
axes[0, 2].legend(frameon=False, fontsize=8, loc="lower left")

axes[1, 0].axis("off")
axes[1, 0].text(0, 0.5, "Raw reads are all 151 bp\\n(no length distribution plot\\nin the raw report)", va="center", fontsize=9, color="0.4")
top_bin = {}
for ax, st in zip(axes[1, 1:], STAGES[1:]):
    g0 = lendist.query("stage == @st")
    fr = []
    for (smp, rd), g in g0.groupby(["sample", "read"]):
        tot = g.value.sum()
        ax.plot(g.position, 100 * g.value / tot, color=RCOL[rd], lw=0.7, alpha=0.7)
        fr.append(100 * g.value.iloc[-1] / tot)
    top_bin[st] = (min(fr), float(np.median(fr)), max(fr), int(g0.position.max()))
    ax.set_yscale("log")
    ax.set(xlabel="Read length (bp, FastQC bins)", title={"trimmomatic": "Trimmomatic", "fastp": "fastp"}[st])
axes[1, 1].set_ylabel("% of reads in length bin")
fig.savefig("fig_quality_length.png", dpi=300, facecolor="white")
plt.show()
for st, (lo, med, hi, b) in top_bin.items():
    print(f"{st}: reads in the top length bin (labelled {b} bp): {lo:.1f}% to {hi:.1f}% of reads per file (median {med:.1f}%)")
""", run=True)

md("""
#### Notes on the trimming results (descriptive)

- **Adapters.** The raw adapter signal is the Nextera transposase sequence (13% to 33% of reads by the 3' end). Trimmomatic leaves 1.2% to 2.3% Nextera at the read end; after fastp no Nextera series reaches MultiQC's 0.1% display cutoff in any file. What fastp leaves, 0.19% to 0.56%, is entirely poly-A in R1, which neither trimmer targets: Trimmomatic leaves the same poly-A (0.20% to 0.57%). Poly-G (1.2% to 4.6% raw) is removed by fastp and reduced to about 0.1% in 3 files by Trimmomatic. So the summary column understates the difference in true adapter removal: it compares Trimmomatic's leftover Nextera with fastp's leftover poly-A.
- **Read loss.** fastp keeps fewer pairs than Trimmomatic in every library, by 0.16 to 0.34 percentage points (farm median 97.81% vs 98.00%), from its default read-quality and N filters, which Trimmomatic does not apply.
- **Length and quality.** Mean read length after trimming is about 141 bp with either tool; mean read quality is the same to two decimals.
- **K9 (negative control)** starts with twice the adapter content of the farms (32.8%), as expected for a library of mostly short inserts, and keeps the fewest pairs (96.0% to 96.4%).
- **N content** is 0.02% at the worst position in every file and does not change.

† **Median length is 151 bp at every stage.** This is not a calculation error. In FastQC's length distribution the top bin (labelled 150 bp, holding the untrimmed 151 bp reads) contains 65% to 85% of reads per file after Trimmomatic and 58% to 81% after fastp (Figure 4), so the median falls in that bin, while the mean is pulled down by the trimmed minority. The median is resolved only to FastQC's bins; the mean is the more informative length summary here.

*Decision (Erika, 2026-12-18): fastp on raw reads, recorded in Step 4 and the decision log.*
""")


# ================================================================== side B
md("""
# Side Analysis B - What Host Removal Removes

*Not part of the final pipeline. Run on Roar by Erika, 2026-12-18; numbers pasted back.*

The rule in Step 5 removed 26% to 43% of reads from the farm libraries (median 37%), 31% from K10 and 55% from K9 (2026-12-12 run). K10 is a ZymoBIOMICS mock community and should contain no cattle DNA, so this was checked three ways.

**1. Chromosome pattern (idxstats, 2026-12-12 run).** The X:autosome ratio of cattle-aligned reads was 0.807 in K10 and 0.847 in K9, inside the farm range (0.691 to 0.875, median 0.83), so the controls do not stand out. Mitochondrial reads were 8 (K10, K6) to 226 (K2) per million cattle-aligned reads, very low for whole cattle cells. Across farms the X ratio followed the microbes (Spearman -0.83 with the Actinobacteria share, +0.93 with the cattle-aligned share), which is not expected if the reads were cattle DNA. Inconclusive on its own.

**2. Alignment quality.** The first 200,000 raw pairs of four libraries were aligned to ARS-UCD1.2 with the pipeline's BWA and summarised (script below).
""")
md("### host_alignment_check_2026-12-18.sh (run on Roar)")
code(r'''
R=${R:-/scratch/evk5387/kenya-amr-2026/results}
BWA=${BWA:-$(ls /storage/group/evk5387/default/kenya-amr-2026/conda-envs/*/bin/bwa | head -1)}
printf "sample\treads\tpct_cattle\tpct_mapq30\tpct_aligned_100bp\tmean_aligned_bp\tmean_identity\tpct_proper_pair\n"
for s in K10 K9 K2 K6; do
  $BWA mem -t 8 $R/resources/host/host.fa.gz <(zcat < $R/00_raw/${s}_R1.fastq.gz | head -n 800000) <(zcat < $R/00_raw/${s}_R2.fastq.gz | head -n 800000) 2>/dev/null |
  awk -v s=$s 'BEGIN{FS="\t"} /^@/{next} $2>=256{next} {n++} int($2/4)%2==1{next}
    {m++; c=$6; a=0; d=0; while(match(c,/[0-9]+[MIDSHN]/)){k=substr(c,RSTART+RLENGTH-1,1); v=substr(c,RSTART,RLENGTH-1)+0; if(k=="M")a+=v; if(k=="I"||k=="D")d+=v; c=substr(c,RSTART+RLENGTH)}
     nm=0; for(i=12;i<=NF;i++) if($i~/^NM:i:/) nm=substr($i,6)+0
     q+=($5>=30); L+=(a>=100); A+=a; I+=1-nm/(a+d); p+=(int($2/2)%2)}
    END{printf "%s\t%d\t%.1f\t%.1f\t%.1f\t%.0f\t%.3f\t%.1f\n",s,n,100*m/n,100*q/m,100*L/m,A/m,I/m,100*p/m}'
done
''')
code("""
# RUN HERE
# Results pasted from Roar, 2026-12-18 (first 200,000 raw pairs per library)
host_check = pd.DataFrame([
    ("K10", "ZymoBIOMICS positive control", 30.5, 21, 0.5),
    ("K9",  "negative control",             55.3, 55, 25.1),
    ("K2",  "farm",                         41.6, 21, 0.5),
    ("K6",  "farm",                         33.8, 21, 0.2),
], columns=["Library", "Role", "% of reads aligned to cattle", "Mean aligned length (bp)", "% of alignments >= 100 bp"])
host_check.style.hide(axis="index").format(precision=1)
""", run=True)
md("""
Mean identity of the aligned part was about 99.8%, so the matches are exact but short.

**Reading.** In K10, K2 and K6 the "cattle" reads align over about 21 bp of a 151 bp read, and only 0.2% to 0.5% of alignments reach 100 bp: these are chance matches of short stretches, not cattle DNA. K9 is different: a quarter of its alignments are full length, so it carries some real cattle DNA.

**3. Index hopping** (Erika's hypothesis). Unlikely for K10: hopped reads would add a similar number of cattle reads to every library, so small libraries would show the highest share, but cattle reads rose with library size (Spearman 0.99 across farms), and K10's reads came without manure taxa (Corynebacterium 0.02% vs farm median 4.45%). Possible for K9, which is small (0.64 million reads). Not shown either way; the other projects on the sequencing lanes are unknown.

**Consequence.** The 2023 analysis and the reruns used the same any-match rule, so they probably lost about a third of their microbial reads. How much that changes genes and species is the question for side analysis C.
""")

# ================================================================== side C
md(f"""
# Side Analysis C - Current vs Stricter Host-Removal Rule

*Not part of the final pipeline. Code: `host-removal-test` branch, commit `{CH}`, cloned at `/storage/group/evk5387/default/kenya-amr-hosttest`; results in `/scratch/evk5387/kenya-amr-hosttest/results`. Submitted 2026-12-18 (Slurm controller job 58847612).*

- **Current rule** (final pipeline): discard a pair if BWA reports any match to the cattle genome.
- **Stricter rule**: discard it only if the better mate reaches a minimum BWA alignment score (+1 per matching base, -4 per mismatch). **Provisional cutoff 60**, to be set from the score table.

Every trimmed pair is aligned once, labelled with its best cattle score, and classified once with Kraken2, so both rules are compared on the same reads without realigning. Changing the cutoff reruns only the summary. The test does not rerun AMR++.

Input:
- Raw reads (same as Step 1), the indexed ARS-UCD1.2 genome from the earlier run
- `config/config.yaml` of the test branch (same fastp and Kraken2 settings as the final pipeline)

Output (`results/summary/`):
- `by_library.tsv`: pairs each rule keeps and discards, the share Kraken2 classifies, and Bray-Curtis distance between the two kept genus profiles (0 = identical)
- `taxonomy_phylum.tsv`, `taxonomy_genus.tsv`, `taxonomy_species.tsv`: taxa kept and discarded by each rule, and in the difference
- `discarded_by_score.tsv`: discarded pairs by alignment score, to choose the cutoff
- `results/02_discarded/`: the discarded reads (score at the end of each read name, e.g. `_AS21`)
""")
md("### config.yaml (test branch)")
code(f("config/config.yaml", HOSTT))
md("### Snakefile (test branch)")
code(f("workflow/Snakefile", HOSTT))
md("### label_pairs.awk")
code(f("workflow/scripts/label_pairs.awk", HOSTT))
md("### summary.py")
code(f("workflow/scripts/summary.py", HOSTT))
md("### submit.sbatch (test branch)")
code(f("profiles/roar/submit.sbatch", HOSTT))
md("""
### Results: PENDING (controller job 58847612)

*To add: discarded pairs by score (to set the cutoff); pairs kept by each rule per library; what the extra reads kept by the stricter rule are (phylum, genus); Bray-Curtis between the two kept profiles; then a decision on whether the final pipeline's host rule changes.*
""")

# ================================================================== end
md("""
# Reproducibility Note

- Every rule writes one log to `results/logs/`. Keep them with the results.
- After the final run, record the exact environments: `conda list -p <env>` for each folder in `/storage/group/evk5387/default/kenya-amr-2026/conda-envs`.
- This notebook is rebuilt by `build_notebook.py` (same branch) from the three code branches, so the code shown always matches a commit. Each update is one commit on `lab-notebook` with a message saying what changed.
""")

nb = nbf.v4.new_notebook()
nb.cells = cells
nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
nb.metadata["language_info"] = {"name": "python"}
client = NotebookClient(nb, timeout=300, kernel_name="python3", resources={"metadata": {"path": str(DATA)}})
with client.setup_kernel():
    for i, c in enumerate(nb.cells):
        if c.cell_type == "code" and c.metadata.get("run_here"):
            client.execute_cell(c, i)
            if any(o.get("output_type") == "error" for o in c.outputs):
                sys.exit(f"cell {i} failed: {c.outputs}")
for c in nb.cells:
    c.metadata.pop("run_here", None)
    if c.cell_type == "code" and not c.outputs:
        c.execution_count = None
nbf.validate(nb)
nbf.write(nb, OUT)
print("wrote", OUT, len(nb.cells), "cells")
