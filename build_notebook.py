"""Build the Kenya AMR lab notebook (Jupyter) from the pipeline repositories plus analysis cells.

Usage: python build_notebook.py <final-pipeline checkout> <snakemake-replication checkout>/workflow \
                                <host-removal-test checkout> <depth-test checkout> <depth-test-10m checkout> <data dir> <out.ipynb>
<data dir> holds trimming_comparison_per_sample.tsv, multiqc/ (the three MultiQC reports) and data/ (result tables).
NB_LEVEL=1..6 builds the notebook as it stood after each update of 2026-12-22/23 (default: everything).
Script and config cells are copied verbatim from the checkouts; only cells starting "# RUN HERE" are executed.
"""
import os
import re
import subprocess
import sys
from pathlib import Path

import nbformat as nbf
from nbclient import NotebookClient

FINAL, REPL, HOSTT, DEPTH, DEPTH10, DATA, OUT = (Path(a) for a in sys.argv[1:8])
L = int(os.environ.get("NB_LEVEL", "99"))   # build stages, so each update is its own commit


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


CF, CR, CH, CD, CD10 = commit(FINAL), commit(REPL), commit(HOSTT), commit(DEPTH), commit(DEPTH10)
GH = "https://github.com/gandalab/Kenya-AMR"
FP_DIR = "/storage/group/evk5387/default/kenya-amr-final"
FP_RES = "/scratch/evk5387/kenya-amr-final/results"

# ================================================================== header
REPOROWS = [
    (1, f"| Final pipeline | [`final-pipeline`]({GH}/tree/final-pipeline) | `{CF}` | Only the steps in the paper (Steps 0 to 9) |"),
    (1, f"| Host-removal test | [`host-removal-test`]({GH}/tree/host-removal-test) | `{CH}` | Side analysis C |"),
    (4, f"| Depth test | [`depth-test`]({GH}/tree/depth-test) | `{CD}` | Side analysis D |"),
    (1, f"| 2023 replication and tool comparisons | [`snakemake-replication`]({GH}/tree/snakemake-replication) | `{CR}` | Side analysis A |"),
    (1, f"| This notebook | [`lab-notebook`]({GH}/tree/lab-notebook) | | Updated in place; every change is a commit |"),
]
md(f"""
# Kenya Dairy Resistome: Analysis Notebook

Principal Investigator: Erika Ganda

Roar Collab runs: Erika Ganda. Pipeline code and this notebook drafted with Claude and reviewed by Erika.

Edited on: {'December 23rd' if L >= 5 else 'December 22nd'}, 2026

**Purpose: To document, step by step, the final analysis of the Kenya dairy manure shotgun metagenomes (26 libraries: 24 farms, K9 negative extraction control, K10 ZymoBIOMICS positive control), so every number in the paper can be traced to a rule, a setting and a log, and to keep the side analyses that informed each decision in one place.**

*Note: The only files you should be altering are the config files (`config/config.yaml`, `config/qc_signoff.yaml`). Rules and scripts are shown here so you can see exactly what runs, not to be edited.*

| Code | Branch | Commit | Role |
|---|---|---|---|
""" + "\n".join(r for lv, r in REPOROWS if L >= lv) + """

*How to read this notebook: script and config cells are copied verbatim from the branches above and are for reference only; they run on Roar, not here. Cells that start with `# RUN HERE` read result files (in `data/`, `multiqc/` and the trimming table) and build the tables and figures. Results marked **PENDING** are not in yet.*
""")

def status(lv_res):
    """Pick the status text for the highest level reached."""
    return [t for lv, t in lv_res if L >= lv][-1]

md(f"""
## Status at a glance ({'December 23rd' if L >= 5 else 'December 22nd'}, 2026)

| Step | What | Status |
|---|---|---|
| 0 | Environments, repository layout, how to run | Done |
| 1 | Raw reads from SRA (PRJNA1069049) | Done, 26 libraries |
| 2 | Trimming with fastp | Done |
| 3 | Read QC (FastQC + MultiQC before and after trimming) | Done |
| 4 | Read-QC sign-off | **Approved 2026-12-18 (fastp)** |
| 5 | Host removal (ARS-UCD1.2, minimum alignment score 60) | {status([(1, "Rule switched 2026-12-21; results pending here"), (3, "Done: final rerun job 58903995, finished 2026-12-21")])} |
| 6 | Taxonomy (Kraken2 + Bracken) | {status([(1, "PENDING"), (3, "Done (same run)")])} |
| 7 | Resistome (AMR++ v4 / MEGARes 4.00, gene fraction 0.8) | {status([(1, "PENDING"), (3, "Done (same run); MLS23S question open (side E)")])} |
| 8 | Reads kept per step; K9 and K10 controls report | {status([(1, "PENDING"), (3, "Done; no decontam (decided 2026-12-19)")])} |
| 9 | Tool and database versions | Listed |
| A | Side: Trimmomatic vs fastp | Done; decided fastp |
| B | Side: what host removal removes (alignment check) | Done |
| C | Side: current vs stricter host-removal rule | {status([(1, "PENDING"), (2, "Done (job 58868328); stricter rule adopted 2026-12-21")])} |
| D | Side: sequencing depth vs resistome counts | {status([(1, "Not started"), (4, "**PENDING** (job 58940932, submitted 2026-12-22)"), (5, "Done (jobs 58940932 and 58945713): mostly depth; +14% outside MLS23S")])} |
| E | Side: MLS23S (one 23S rRNA reference) | {status([(1, "Not started"), (4, "**OPEN**, not verified on the final matrix"), (6, "Verified on the final matrix (41.0% of farm counts); **reporting OPEN**")])} |
""")

DECISIONS = [
    (1, "| 2026-12-15 | `holstein.fa` (2023 host genome) is unrecoverable; ARS-UCD1.2 (GCF_002263795.1) is the documented substitute. | Erika | Step 5 |"),
    (1, "| 2026-12-16 | Final resistome: AMR++ v4 / MEGARes 4.00, SNP-confirmed counts, gene fraction 0.8. Report K9 and K10 first; decontam (K9 only) only if the controls call for it; no Zymo-based or SNP-gene deletion. | Erika | Steps 7, 8 |"),
    (1, "| 2026-12-16 | Trimmomatic (AMR++ v2 settings) rejected after MultiQC review: adapter content not cleaned. Try fastp. | Erika | Side A |"),
    (1, "| 2026-12-18 | **Read QC approved: fastp 1.4.0 on raw reads.** Nextera adapter removed to below 0.1% in every file (Trimmomatic left 1.2% to 2.3%); fastp loses 0.16 to 0.34 percentage points more pairs. Sign-off fingerprint `8c0da9bb92f7`. | Erika | Step 4, Side A |"),
    (1, "| 2026-12-18 | Clean final pipeline with only the paper's steps (branch `final-pipeline`); side work stays in this notebook and on other branches. | Erika | Step 0 |"),
    (1, "| 2026-12-18 | Host removal: keep the any-match rule for the first final run (job 58846705) and test a stricter rule in parallel. The alignment check showed most removed reads are short chance matches, not cattle DNA. | Erika | Sides B, C |"),
    (1, "| 2026-12-18 | Every command given for Roar uses absolute paths. | Erika | Step 0 |"),
    (1, "| 2026-12-18 | This notebook lives in GitHub (branch `lab-notebook`) and is updated in place, one commit per change. | Erika | |"),
    (3, "| 2026-12-19 | **No decontam.** In her words: \"no decontam it is obvious negative control was clean, taxonomy on positive control tracks although the proportions are off - that should be noted\". The SNP-confirmed matrix stays as produced. The K10 skew is to be noted in the manuscript. | Erika | Step 8 |"),
    (3, "| 2026-12-19 | Scope of later work: one uniform assembly for all libraries; per-sample MAGs first (co-assembly only later, kept separate); contig-level resistance, mobile element, virulence and toxin genes; Kraken2 pathogen hits need contig or MAG confirmation; Procrustes taxonomy vs resistome comparison dropped; one dense paper. Nothing run yet. | Erika | |"),
    (2, "| 2026-12-21 | **Host removal switched to a minimum alignment score of 60** (final-pipeline commit `5515cd2`), justified on the ZymoBIOMICS control: with no minimum it lost 31% of its pairs, 99% of them bacterial; at 60 it loses 0.13%. Keep the old-rule outputs for an old vs new comparison per sample. | Erika | Step 5, Side C |"),
    (3, "| 2026-12-21 | New work runs on the `one_sc_default` allocation (`sla-prio` partition) instead of `open` (final-pipeline commit `0409ede`). | Erika | Step 0 |"),
    (5, "| 2026-12-22 | Deeper tier at 10 M pairs, 17 farms, common arm only, run separately (submitted by Erika as job 58945713). | Erika | Side D |"),
    (4, "| 2026-12-22 | Depth test approved, on **all 24 farms at once** (\"i cannot draw conclusions on a single farm\"), with a matched-depth arm, a common-depth arm and a per-farm GC check. | Erika | Side D |"),
]
md("""
## Decision log

| Date | Decision | By | Where |
|---|---|---|---|
""" + "\n".join(r for lv, r in DECISIONS if L >= lv))

if L >= 4:
    QD = '| 2026-12-21 | Resistome counts rose faster than depth under the stricter host rule (+77% counts on +59% pairs). Mostly depth: at matched depth the median ratio is 0.93 (all genes) and 1.14 without MLS23S. No claim on absolute counts without that caveat. | Side D |' if L >= 5 else '| 2026-12-21 | Resistome counts rose faster than depth under the stricter host rule (+77% counts on +59% pairs). Depth and the 0.8 gene-fraction threshold, or the rescued reads themselves? | Side D (running) |'
    QK = '\n| 2026-12-22 | K26 at 1.9 M pairs: 1,052 raw MLS23S counts, 0 confirmed. Unexplained. | Side D |' if L >= 5 else ''
    QE = "| 2026-12-22 | MLS23S: one C. difficile 23S rRNA reference (MEG_3988), confirmed at a single position, carries 40.1% of farm counts in the final matrix (MLS23S 41.0%, median 65.0% per farm). Likely 23S rRNA from other organisms (inferred, not tested). **How to report it is Erika's call.** | Side E |" if L >= 6 else "| 2026-12-22 | MLS23S: one C. difficile 23S rRNA reference, confirmed at a single position, carries about half of all farm counts. Natural 23S sequence from other bacteria, or resistance? Not verified on the final matrix; handling is Erika's call. | Side E |"
    md(f"""
## Open questions

| Raised | Question | Where |
|---|---|---|
{QD}{QK}
{QE}
| 2026-12-21 | No decontam was decided when K9 had 1 count; under the stricter rule it has 14 (Step 8). Reasoning unchanged, but Erika has not re-confirmed. | Step 8 |
| 2026-12-19 | Bracken threshold 0 (minimum reads per species) is carried over from 2023 and not re-decided. | Step 6 |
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
│   ├── scripts/              # split_host.awk, reads_per_step.py, controls_report.R
│   └── resources/adapters_truseq_nextera.fa
└── profiles/roar/            # SLURM profile + submit.sbatch

{FP_RES}/
├── 00_raw/            # FASTQ from SRA
├── 01_trimmed/        # fastp JSON and HTML (trimmed reads are temporary)
├── 02_qc/             # FastQC, multiqc_pretrim.html, multiqc_posttrim.html, sign-off
├── 03_host_removed/   # non-host reads, host_stats.tsv (pairs removed, best-score bins)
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

md("### SLURM profile (`profiles/roar/config.yaml`)\n\nJobs run on the `one_sc_default` allocation, partition `sla-prio` (Erika's choice, 2026-12-21; shared allocation of 120 CPUs and 960 GB).")
code(f("profiles/roar/config.yaml"))
md("### submit.sbatch\n\nRuns Snakemake itself as a small, long job; it submits every rule as its own SLURM job. Works from any folder.")
code(f("profiles/roar/submit.sbatch"))

md("### How to run (absolute paths, from any folder)")
code(f"""
# Update the clone
git -C {FP_DIR} pull

# Dry run: lists every job, runs nothing (Snakemake runs from the repository root).
# In an interactive shell put Miniforge first on PATH, or Roar's old conda 4.11 answers instead.
export PATH=/storage/work/evk5387/miniforge3/bin:$PATH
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

Trimmed pairs are aligned to the cattle genome ARS-UCD1.2 (RefSeq GCF_002263795.1) with BWA-MEM, and **a pair is discarded only when the best alignment score of either mate is 60 or more** (BWA scores +1 per matching base and -4 per mismatch, so roughly 60 matching bases). ARS-UCD1.2 replaces the 2023 file `holstein.fa`, whose assembly was never recorded and which cannot be recovered (decision 2026-12-15). The genome is downloaded by the pipeline and checked against NCBI's MD5.

**Why a minimum score (decision 2026-12-21).** The first final run used the AMR++ v2 rule, which discards a pair on *any* BWA match. That removed 26% to 43% of each farm library and 31% of the ZymoBIOMICS control, which contains no cattle DNA; 99% of the control's removed reads classify as bacteria, and the removed reads align over about 21 bp (side analyses B and C). With a minimum of 60, the control loses 0.13%, farms lose 0.04% to 2.73%, and K9 still loses 17.5%, consistent with the real cattle DNA seen in it.

Input:
- Trimmed pairs from Step 2
- `host` section of `config/config.yaml`
- `results/02_qc/qc_approved.ok`

Output:
- `results/03_host_removed/{sample}_R{1,2}.fastq.gz` (non-host pairs)
- `results/03_host_removed/{sample}.host_stats.tsv` (pairs in, pairs removed, the cutoff, pairs per best-score bin of 10)

*To change the cutoff: `host.min_alignment_score` in `config/config.yaml`. Host removal and everything after it rerun.*
""")
md("### config.yaml: host section")
code(yaml_block("config/config.yaml", "host"))
md("### Snakemake rules (`rules/host.smk`)")
code(rule("workflow/rules/host.smk", "download_host_genome"))
code(rule("workflow/rules/host.smk", "bwa_index_host"))
code(rule("workflow/rules/host.smk", "remove_host"))
md("### split_host.awk")
code(f("workflow/scripts/split_host.awk"))
if L >= 3:
    md("""
### Results (final rerun with the stricter rule, job 58903995, 163/163 steps, 6 h 06 min, finished 2026-12-21)

Per library, read pairs kept after host removal and SNP-confirmed resistome counts under the old (any match, run of 2026-12-18) and the new rule (score 60 or more). The old-rule outputs are kept on Roar at `/scratch/evk5387/kenya-amr-final/results_anymatch_2026-12-18/`.
""")
    code("""
# RUN HERE
hr = pd.read_csv(BASE / "data" / "host_rule_per_sample.tsv", sep="\\t")
hr["depth_gain"] = hr.kept_new / hr.kept_old
hr["amr_gain"] = hr.amr_new / hr.amr_old
farms_hr = hr[hr.role == "farm"]
print(f"Farms: removed {farms_hr.pct_removed_old.min():.2f} to {farms_hr.pct_removed_old.max():.2f}% (median {farms_hr.pct_removed_old.median():.2f}) "
      f"under the old rule, {farms_hr.pct_removed_new.min():.2f} to {farms_hr.pct_removed_new.max():.2f}% (median {farms_hr.pct_removed_new.median():.2f}) now")
print(f"Depth gain {farms_hr.depth_gain.min():.2f}x to {farms_hr.depth_gain.max():.2f}x (median {farms_hr.depth_gain.median():.2f}x); "
      f"total {farms_hr.kept_old.sum()/1e6:.1f} M to {farms_hr.kept_new.sum()/1e6:.1f} M pairs (+{100*(farms_hr.kept_new.sum()/farms_hr.kept_old.sum()-1):.1f}%)")
print(f"Resistome counts +{100*(farms_hr.amr_new.sum()/farms_hr.amr_old.sum()-1):.1f}% across farms; per farm {farms_hr.amr_gain.min():.2f}x to {farms_hr.amr_gain.max():.2f}x")
show = hr.assign(kept_old=(hr.kept_old/1e6).round(2), kept_new=(hr.kept_new/1e6).round(2))
show = show[["sample", "role", "kept_old", "kept_new", "pct_removed_old", "pct_removed_new", "amr_old", "amr_new", "depth_gain", "amr_gain"]]
show.columns = ["Library", "Role", "Kept, old (M pairs)", "Kept, new (M pairs)", "% removed, old", "% removed, new",
                "AMR counts, old", "AMR counts, new", "Depth gain", "Count gain"]
show.style.hide(axis="index").format(precision=2).format("{:,}", subset=["AMR counts, old", "AMR counts, new"])
""", run=True)
    md("#### Figure 5. Old vs new host rule: share removed, and resistome counts against depth")
    code("""
# RUN HERE
fig, (b1, b2) = plt.subplots(1, 2, figsize=(12, 4.2), constrained_layout=True, gridspec_kw={"width_ratios": [1.6, 1]})
order_hr = sorted(hr["sample"], key=lambda s: int(s[1:]))
h = hr.set_index("sample").loc[order_hr]
xx = np.arange(len(order_hr))
c_old, c_new = cm.viridis(0.2), cm.viridis(0.75)
b1.bar(xx - 0.2, h.pct_removed_old, 0.4, color=c_old, label="Any match (old)")
b1.bar(xx + 0.2, h.pct_removed_new, 0.4, color=c_new, label="Score 60 or more (new)")
b1.set_xticks(xx); b1.set_xticklabels(order_hr, rotation=90)
b1.set(ylabel="% of trimmed pairs removed as cattle", title="Host removal by library")
b1.legend(frameon=False, fontsize=8)
f_ = h[h.role == "farm"]
b2.scatter(f_.depth_gain, f_.amr_gain, s=30, color=cm.viridis(0.45), edgecolor="white", lw=0.5, zorder=3)
lim = (1.25, 2.1)
b2.plot(lim, lim, color="0.5", ls="--", lw=0.8)
b2.text(2.05, 2.0, "counts = depth", ha="right", va="top", fontsize=8, color="0.4")
for s_, r_ in f_.iterrows():
    if r_.amr_gain > 1.85 or r_.amr_gain < 1.37:
        b2.annotate(s_, (r_.depth_gain, r_.amr_gain), xytext=(4, 2), textcoords="offset points", fontsize=8)
b2.set(xlim=lim, ylim=lim, xlabel="Depth gain (new / old pairs)", ylabel="Resistome count gain (new / old)",
       title="Farms: counts vs depth")
fig.savefig("figures/fig5_host_rule_old_new.png", dpi=300, facecolor="white")
plt.show()
""", run=True)
    md("""
Composition barely moves between the rules (genus Bray-Curtis 0.012 to 0.075 per farm, side C), but every farm gains 36% to 76% more reads. Resistome counts rose faster than depth in most farms (+77% counts on +59% pairs overall). Whether that is depth acting through the 0.8 gene-fraction threshold or genes carried by the rescued reads is the question of side analysis D; **no claim should rest on absolute counts until it is answered.**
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
if L >= 3:
    md("""
### Results (stricter-rule run)

- Kraken2 classifies few farm reads against the 2023 Standard database: median 12.18% of kept pairs (13.20% under the old rule). Under the old rule the farm range was 9.2% to 50.3%, with K6, K15 and K28 the highest. K10 99.5%. Worth a sentence in the methods; also an argument for the planned assembly work.
- The reads rescued by the stricter rule are mostly unclassified (about 13% classify), so they add little to the classified profile; what does classify shifts towards AT-rich taxa (side C).
- K10 composition: Step 8.
""")
else:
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
if L >= 3:
    md(f"""
### Results (stricter-rule run)

- SNP-confirmed resistome counts per farm: 1,331 (K1) to 297,140 (K6), median 16,896, scaling with depth (table in Step 5).
- K9: 14 counts; K10: 2,081,930 counts (Step 8).
- **Open (side E):** {'one MLS23S reference (MEG_3988), a C. difficile 23S rRNA gene confirmed at a single position, carries 40.1% of farm counts in this matrix (MLS23S as a group 41.0%, per-farm median 65.0%). How to report it is Erika' + "'" + 's call.' if L >= 6 else 'one MLS23S reference, a C. difficile 23S rRNA gene confirmed at a single position, carried 50.9% of farm counts in the old-rule matrix. Not yet checked in this matrix.'} It affects every resistome figure and diversity measure.
""")
else:
    md("### Results: PENDING (final run)")

# ================================================================== step 8
md("""
# Step 8 - Reads Kept per Step and the Controls Report

Two descriptive summaries. `reads_per_step.py` counts read pairs left after trimming, host removal, Kraken2 classification and the resistome, per library. `controls_report.R` lists the gene groups and species in K9 (negative) and K10 (ZymoBIOMICS), and what decontam (prevalence method, threshold 0.5, K9 as the only negative) **would** flag. Nothing is removed from the farm counts; whether decontam is applied is decided after the controls are reviewed (decision 2026-12-16).

Input:
- fastp JSON, host_stats files, Kraken2 reports, the SNP-confirmed matrix, Bracken files for K9 and K10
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
if L >= 3:
    md("""
### Results

**Reads per step (farms).** Trimming kept 97.5% to 98.2% of pairs (K9 96.0%). Host removal now takes 0.04% to 2.73% (Step 5). Kraken2 classifies a median of 12.18% of what remains (Step 6).

**Read QC on the full run.** FastQC finds no Nextera adapter curve after trimming; poly-G gone; poly-A at most 0.56%; Q30 after filtering 93.5% to 95.4% (median 95.0%); mean read length 130.7 to 142.6 bp; fastp duplication 16.5% to 28.5% (K10 76% by FastQC, expected for a mock community). The sign-off fingerprint matched. The trimming sign-off holds.

**K9, negative control.** 14 counts in 3 gene groups: QACG 9, MERD 3, MDTI 2. All three occur in farms and together carry 0.1% of all farm counts; K9 is 0.08% of a median farm (16,896). QACG is in all 24 farms, so prevalence-based decontam would not flag it. Under the old rule K9 had 1 count (MERD), with 1.84x fewer reads. Its Bracken profile is low-level carryover of the Zymo organisms plus skin or reagent taxa (Cutibacterium acnes 4.8% in the old-rule run).

**Decision (Erika, 2026-12-19): no decontam.** Taken on the old-rule numbers; the reasoning is the same at 14 counts.

**K10, ZymoBIOMICS positive control.** 99.5% of pairs classified; all 8 bacterial members recovered, 98.2% of classified reads. The two yeasts are missing because the Kraken2 Standard database holds no fungi. Resistome 2,081,930 counts. Composition is skewed with GC (below). **To note in the manuscript.**
""")
    code("""
# RUN HERE
z = pd.read_csv(BASE / "data" / "k10_zymo_bracken_by_rule.tsv", sep="\\t")
z["obs_exp_new"] = z.pct_new_rule / 12.5          # 8 bacteria at an even 12.5% of the bacterial genomic DNA
z["obs_exp_old"] = z.pct_old_rule / 12.5
zs = z.sort_values("gc_pct", ascending=False)[["species", "gc_pct", "pct_old_rule", "pct_new_rule", "obs_exp_new"]]
zs.columns = ["Species", "GC %", "% old rule (Bracken)", "% new rule (Bracken)", "Observed / expected, new"]
zs.style.hide(axis="index").format(precision=2)
""", run=True)
    md("#### Figure 6. K10: observed over expected abundance against genome GC, both host rules")
    code("""
# RUN HERE
fig, ax = plt.subplots(figsize=(6.2, 4.2), constrained_layout=True)
ax.axhline(1, color="0.5", ls="--", lw=0.8)
for col, lab, c in [("obs_exp_old", "Any match (old)", cm.viridis(0.2)), ("obs_exp_new", "Score 60 or more (new)", cm.viridis(0.75))]:
    ax.scatter(z.gc_pct, z[col], s=40, color=c, label=lab, edgecolor="white", lw=0.5, zorder=3)
for _, r_ in z.iterrows():
    ax.annotate(r_.species.split()[0][0] + ". " + r_.species.split()[1], (r_.gc_pct, r_.obs_exp_new),
                xytext=(5, -3), textcoords="offset points", fontsize=7.5, style="italic")
ax.set_yscale("log"); ax.set_yticks([0.5, 1, 2, 3]); ax.set_yticklabels(["0.5", "1", "2", "3"])
ax.yaxis.set_minor_formatter(plt.NullFormatter())
ax.set(xlabel="Genome GC (%)", ylabel="Observed / expected (Bracken)", xlim=(30, 72))
ax.legend(frameon=False, fontsize=8, loc="upper left")
fig.savefig("figures/fig6_k10_zymo_gc.png", dpi=300, facecolor="white")
plt.show()
""", run=True)
    md("""
Values are Bracken `fraction_total_reads`; the eight members are 98.3% (old) and 98.2% (new) of classified reads. Expected is an even share of the eight bacteria (12.5% each of their genomic DNA). High-GC Pseudomonas is over-represented and the low-GC Gram-positives under-represented, with L. fermentum the exception. The stricter rule reduces the skew (distance from an even 12.5% each, computed on unrounded Bracken values: 0.317 to 0.266; Bray-Curtis between the rules 0.055) but does not remove it, so the residual skew comes from library preparation, not the pipeline. Descriptive only, not tested.
""")
else:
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

- **Current rule** (final pipeline until 2026-12-21, AMR++ v2): discard a pair if BWA reports any match to the cattle genome.
- **Stricter rule**: discard it only if the better mate reaches a minimum BWA alignment score (+1 per matching base, -4 per mismatch). Cutoff 60{' (provisional when the test was set up)' if L >= 2 else ', provisional, to be set from the score table'}.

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
if L >= 2:
    md("""
### Results (job 58868328, finished 2026-12-19)

The first submission (job 58847612) stopped when the conda environment folder it shared with the replication branch was corrupted (stale file handle). It was resubmitted with its own conda folder as job 58868328 and finished. Summary files: `/scratch/evk5387/kenya-amr-hosttest/results/summary/`.

- **Score distribution.** 34% to 43% of farm pairs had a best cattle score of 10 to 29, the chance-match range. Pairs above 60 are rare in farms.
- **Pairs kept.** The current rule keeps 57% to 74% of farm pairs; the stricter rule (score 60 or more) keeps 97.3% to 99.96%.
- **K10 (no cattle DNA).** The current rule discards 31% of its pairs, 99% of which Kraken2 classifies as bacteria; the stricter rule discards 0.13%.
- **K9.** Still loses 17.5% under the stricter rule: real cattle DNA, as side analysis B found.
- **Composition.** Genus Bray-Curtis between the two kept profiles is 0.012 to 0.075 per farm.
- **What is rescued in farms.** Only about 13% of the rescued pairs classify (43.9 M of 331.5 M). The classified part is microbial and shifts towards lower-GC taxa (tables below).
""")
    md("#### K10 species shares by rule (raw Kraken2 reads, side test)")
    code("""
# RUN HERE
kz = pd.read_csv(BASE / "data" / "k10_zymo_kraken2_by_rule_sidetest.tsv", sep="\\t").sort_values("gc_pct", ascending=False)
kz.columns = ["Species", "GC %", "% current rule", "% stricter rule", "Reads gained (%)"]
kz.style.hide(axis="index").format(precision=1)
""", run=True)
    md("#### Rescued farm reads: genera over- and under-represented against reads kept by both rules")
    code("""
# RUN HERE
ge = pd.read_csv(BASE / "data" / "rescued_reads_genus_enrichment.tsv", sep="\\t").sort_values("gc_pct")
fig, ax = plt.subplots(figsize=(6.4, 4.2), constrained_layout=True)
sc = ax.scatter(ge.gc_pct, ge.ratio, s=20 + 6 * ge.pct_of_kept, c=ge.gc_pct, cmap="viridis", edgecolor="white", lw=0.5, zorder=3)
ax.axhline(1, color="0.5", ls="--", lw=0.8)
nudge = {"Jeotgalibaca": (5, 4), "Jeotgalicoccus": (-6, -10), "Acinetobacter": (2, -12), "Bacteroides": (6, 4)}
for _, r_ in ge.iterrows():
    dx, dy = nudge.get(r_.genus, (5, 2))
    ax.annotate(r_.genus, (r_.gc_pct, r_.ratio), xytext=(dx, dy), textcoords="offset points", fontsize=7.5, style="italic",
                ha="right" if dx < 0 else "left")
ax.set_yscale("log"); ax.set_yticks([0.5, 1, 2]); ax.set_yticklabels(["0.5", "1", "2"])
ax.yaxis.set_minor_formatter(plt.NullFormatter())
ax.set(xlabel="Genome GC (%, typical for the genus)", ylabel="Share of rescued / share of kept reads",
       title="Reads rescued by the stricter rule (classified part)")
ax.text(0.99, 0.97, "Point size: share of kept reads", transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color="0.4")
fig.savefig("figures/figC_rescued_genera_gc.png", dpi=300, facecolor="white")
plt.show()
ge.rename(columns={"genus": "Genus", "gc_pct": "GC %", "pct_of_rescued": "% of rescued", "pct_of_kept": "% of kept", "ratio": "Ratio"}).style.hide(axis="index").format(precision=2)
""", run=True)
    md("""
At phylum level, Bacillota are 31.50% of the classified rescued reads against 20.60% of kept reads, and Actinomycetota 37.73% against 53.71%. So the old rule inflated Corynebacterium and the Actinomycetota share. GC content is the correlate; the mechanism (why short chance matches to cattle favour AT-rich reads) is unknown and was not tested.

**Decision (Erika, 2026-12-21): switch the final pipeline to the stricter rule, score 60 or more** (commit 5515cd2 on `final-pipeline`), anchored on the K10 evaluation. Old outputs kept for comparison. Results of the rerun: Step 5.
""")
else:
    md("""
### Results: PENDING (controller job 58847612)

*To add: discarded pairs by score (to set the cutoff); pairs kept by each rule per library; what the extra reads kept by the stricter rule are (phylum, genus); Bray-Curtis between the two kept profiles; then a decision on whether the final pipeline's host rule changes.*
""")

if L >= 4:
    # ============================================================== side D
    md(f"""
# Side Analysis D - Depth Test: Depth or Reads Behind the Higher Counts?

*Not part of the final pipeline. Code: `depth-test` branch, commit `{CD}`, cloned at `/storage/group/evk5387/default/kenya-amr-depthtest`; results in `/scratch/evk5387/kenya-amr-depthtest/results`. Approved by Erika 2026-12-22 for all 24 farms at once ("i cannot draw conclusions on a single farm"). Submitted 2026-12-22 about 11:01 AM ET, Slurm controller job 58940932, on `one_sc_default`.*

With the stricter host rule, farms gained 1.36x to 1.76x read pairs but 1.34x to 2.01x resistome counts (+77% counts on +59% pairs). Either the rescued reads carry resistance genes at a higher rate, or the 0.8 gene-fraction threshold lets more genes qualify once coverage is deeper.

- **Arm A, matched depth.** Each library's stricter-rule reads are subsampled (seqtk, seed 42) back to the depth the old rule left it. Counts near the old-rule counts mean depth explains the rise; clearly above mean the rescued reads carry genes.
- **Arm B, common depth.** Every library subsampled to 1,900,000 pairs (just under K1, the shallowest farm), to see whether uneven depth distorts comparisons between farms.

Both arms are scored in one AMR++ v4 run at gene fraction 0.8. K9 is included; K10 is left out (99 M pairs, answers neither question).

Input:
- `{FP_RES}/03_host_removed/` (stricter-rule reads from the final rerun)
- `config/depths.tsv`: per library, new and old pairs and counts (from Step 5)

Output (`results/summary/`):
- `counts_by_depth.tsv`: counts per library and arm, `obs_over_old`, `obs_over_proportional`
- `subsampled_pairs.tsv`: pairs actually drawn, checked against the target
""")
    md("### README.md (depth-test)")
    code(f("README.md", DEPTH))
    md("### config.yaml (depth-test)")
    code(f("config/config.yaml", DEPTH))
    md("### depths.tsv (first rows)")
    code("\n".join(f("config/depths.tsv", DEPTH).splitlines()[:6]) + "\n...")
    md("### Snakefile (depth-test)")
    code(f("workflow/Snakefile", DEPTH))
    md("### depth_summary.py")
    code(f("workflow/scripts/depth_summary.py", DEPTH))
    if L >= 5:
        md(f"""
### Results (job 58940932)

AMR++ and all subsampling finished; only the summary rule failed (Slurm job 58943827): it passed a rule's whole output, a Namedlist, where `open()` needs one path. Fixed on `depth-test` as `e1fd734` (the rule passes `output[0]`, and a library missing from the matrix is now an error, not a silent skip). The summary was rerun outside Roar on the copied files, so nothing on Roar was rerun. Every farm library is within 0.11% of its target depth; K9 has only 264,831 pairs, so it sits below the 1.9 M common depth.

Files: `data/depth_test_counts_by_depth.tsv` (summary output) and `data/depth_test_detail.tsv` (the same libraries split into MLS23S and everything else, with raw and SNP-confirmed counts).
""")
        code("""
# RUN HERE
dd = pd.read_csv(BASE / "data" / "depth_test_detail.tsv", sep="\\t")
mt = dd[dd.arm == "matched"].copy()   # each farm cut back to the depth the old host rule left it
cm_ = dd[dd.arm == "common"].copy()   # each farm cut to 1.9 M pairs
for col, lab in [("ratio_all", "all gene groups"), ("ratio_nomls", "MLS23S excluded")]:
    print(f"Matched depth, {lab}: median {mt[col].median():.2f} of old-rule counts "
          f"(range {mt[col].min():.2f} to {mt[col].max():.2f}); {(mt[col] > 1).sum()} of {len(mt)} farms above 1.0")
print(f"Common depth (1.9 M pairs): median {cm_.rich_all.median():.0f} gene groups ({cm_.rich_nomls.median():.0f} without MLS23S, "
      f"range {cm_.rich_nomls.min()} to {cm_.rich_nomls.max()}); counts without MLS23S median {cm_.conf_nomls.median():.1f} "
      f"(range {cm_.conf_nomls.min()} to {cm_.conf_nomls.max()})")
print(f"MLS23S share of SNP-confirmed counts at common depth: median {100 * (cm_.conf_mls / cm_.conf_all).median():.0f}%")
print(f"MLS23S confirmation rate (confirmed / raw MLS23S counts), libraries with any confirmed: "
      f"{100 * dd.loc[dd.mls_confirm_rate > 0, 'mls_confirm_rate'].min():.1f}% to {100 * dd.mls_confirm_rate.max():.1f}%")
t = mt[["sample", "pairs", "old_all", "conf_all", "ratio_all", "old_nomls", "conf_nomls", "ratio_nomls"]].sort_values("ratio_nomls")
t.columns = ["Farm", "Pairs (old-rule depth)", "Old-rule counts", "Counts, new rule", "Ratio",
             "Old-rule counts, no MLS23S", "Counts, no MLS23S", "Ratio, no MLS23S"]
t.style.hide(axis="index").format(precision=2).format("{:,}", subset=["Pairs (old-rule depth)", "Old-rule counts", "Counts, new rule",
                                                                      "Old-rule counts, no MLS23S", "Counts, no MLS23S"])
""", run=True)
        md("#### Figure D. Matched depth: counts from new-rule reads over old-rule counts, per farm")
        code("""
# RUN HERE
fig, ax = plt.subplots(figsize=(10, 4), constrained_layout=True)
o = mt.sort_values("ratio_nomls")
xx = np.arange(len(o))
ax.axhline(1, color="0.5", ls="--", lw=0.8)
ax.scatter(xx, o.ratio_all, s=34, color=cm.viridis(0.2), label="All gene groups", zorder=3, edgecolor="white", lw=0.5)
ax.scatter(xx, o.ratio_nomls, s=34, color=cm.viridis(0.75), label="MLS23S excluded", zorder=3, edgecolor="white", lw=0.5)
ax.set_xticks(xx); ax.set_xticklabels(o["sample"], rotation=90)
ax.set(ylabel="Counts at old-rule depth / old-rule counts", title="Same depth, different reads (median: all 0.93, MLS23S excluded 1.14)")
ax.legend(frameon=False, fontsize=8, loc="upper left")
fig.savefig("figures/figD_depth_matched.png", dpi=300, facecolor="white")
plt.show()
""", run=True)
        md(f"""
**Reading it.** At the old rule's own depth, the new rule's reads return a median 0.93 of the old counts with every gene group in, and 1.14 with MLS23S left out (up to 1.63, K22). So the +77% at full depth is mostly depth, but not entirely: outside MLS23S the rescued reads add about 14% at the median farm. Both numbers come from the same run; they point opposite ways because MLS23S counts fall while the rest rise. The low point, K8 at 0.12, rests on very few counts (7 against 56 outside MLS23S).

**Common depth is too shallow to compare farms.** At 1.9 M pairs the median farm keeps 8 gene groups (7 without MLS23S), and MLS23S is most of what remains.

**Unexplained: K26 at common depth** has 1,052 raw MLS23S counts and **0** SNP-confirmed, while its matched arm confirms 14,579. SNP confirmation is per read, not all or nothing (6.6% to 53% of raw MLS23S counts are confirmed, depending on the library), so a zero at about 50x coverage of the gene is not expected. No explanation yet; recorded as it is.

### Deeper tier: 10 M pairs, 17 farms (job 58945713)

Because 1.9 M pairs left nothing to compare, a second run subsamples the 17 farms with at least 10 M kept pairs to exactly 10 M (common arm only; branch `depth-test-10m`, commit `{CD10}`, its own results folder, run directory and conda folder). Submitted by Erika 2026-12-22 1:36 PM ET; 22 of 22 steps completed. An accidental duplicate (58945714) was cancelled after 13 seconds.
""")
        md("### config.yaml (depth-test-10m)")
        code(f("config/config.yaml", DEPTH10))
        code("""
# RUN HERE
t10 = pd.read_csv(BASE / "data" / "depth_test_10m.tsv", sep="\\t")
print(f"{len(t10)} farms; largest deviation from 10 M pairs: {100 * (t10.pairs / 1e7 - 1).abs().max():.2f}%")
print(f"Median farm at 10 M: {t10.rich_nomls.median():.0f} gene groups without MLS23S (range {t10.rich_nomls.min()} to {t10.rich_nomls.max()}), "
      f"{t10.rich_all.median():.0f} with it; counts {t10.counts_all.median():,.0f} ({t10.counts_nomls.median():,.0f} without MLS23S)")
""", run=True)
        md("""
How much richness still follows each farm's original sequencing depth, on the same 17 farms (Spearman rho, from the paper-figure analysis of 2026-12-22, not recomputed here):

| Depth | rho, richness vs original depth |
|---|---|
| Full depth | 0.62 |
| 1.9 M common | 0.14 |
| **10 M common** | **0.01** |

No farm at 10 M repeated K26's raw-but-unconfirmed MLS23S. Dropping the seven shallowest farms to reach 10 M removes the shallow end of the depth range, which needs a sentence in the methods. The farm-factor comparison built on this run belongs to the paper figures (Fig 5), not to this notebook.
""")
    else:
        md("""
### Results: PENDING (controller job 58940932)

*To add: arm A `obs_over_old` per farm; arm B counts and richness at common depth; then whether any absolute-count claim can stand. A per-farm GC check (command given to Erika 2026-12-22) is also pending.*
""")

    # ============================================================== side E
    if L >= 6:
        md("""
# Side Analysis E - MLS23S: One Reference Dominates the Counts

*Found 2026-12-22; checked on every matrix the same day. Read-only: nothing changed in the pipeline. Record: `00.Claude-Work-Records/13_mls23s_check_2026-12-22.md`. **How to report it is Erika's open decision.***

**Verified on the final (stricter-rule) matrix.** The figures first raised elsewhere (41% pooled, median 65% per farm) match this matrix exactly:

| Matrix | MLS23S rows | Pooled farm share | Per-farm median | Range |
|---|---|---|---|---|
| 2026-12-12, Trimmomatic, gene fraction 0 | 27 | 17.1% | 21.5% | 3.4% to 44.4% |
| 2026-12-18, old host rule, gene fraction 0.8 | 20 | 51.1% | 77.5% | 10.9% to 97.3% |
| **2026-12-21 final, stricter host rule** | 21 | **41.0%** | **65.0%** | **7.9% to 98.1%** |

- **It is one reference.** MEG_3988 alone carries 488,003 of 1,218,238 farm counts in the final matrix (40.1%); in the 2026-12-18 matrix it carried 50.9%, with the next MLS23S reference at 328 counts. MEGARes maps it to CARD ARO:3004654, NR_076234.1, *Clostridioides difficile* 23S rRNA with a mutation conferring erythromycin and clindamycin resistance.
- **One position decides it.** Its only SNP rule is `Nuc:C658T` (flanks AGGTG/GGAGC). Not the classic peptidyl transferase site (A2058/A2059, *E. coli* numbering).
- **Too many counts for the *C. difficile* present.** Bracken puts *C. difficile* at 0.179% of classified farm reads (0.025% K6 to 0.677% K2). Even scaled to all kept reads, that supplies about 30x fewer 23S reads than observed. The likely source is conserved 23S rRNA from other organisms. **Inference, not tested** (assumes typical 23S copy number and genome size).
- **Not the cause of the count rise.** Between host rules MLS23S rose 42.1% while everything else rose 113.8% (total +77.1%, depth +58.9%).
- **Confirmation rate varies six-fold between libraries** (6.6% K6 to 53% K2 in the depth test), so confirmed MLS23S totals move with that rate as well as with abundance.

Options listed in record 13 (no action taken; standing decision of 2026-12-16 is no SNP-gene deletion): (1) report rRNA-mutation groups separately from acquired genes; (2) report with and without MLS23S as a sensitivity analysis; (3) pull the MEG_3988 reads and classify them, the test that would settle the origin; (4) leave as is and discuss as a limitation.
""")
    else:
        md("""
    # Side Analysis E - MLS23S: One Reference Dominates the Counts (OPEN)

    *Found 2026-12-22. Not resolved, nothing changed in the pipeline. Record: `00.Claude-Work-Records/13_mls23s_check_2026-12-22.md`.*

    - In the old-rule SNP-confirmed matrix (2026-12-18), one MEGARes reference, **MEG_3988**, a *Clostridioides difficile* 23S rRNA gene confirmed by a single SNP rule (Nuc:C658T), carries **50.9% of all farm counts**. The MLS23S group as a whole is 51.1% pooled, per-farm median 77.5%.
    - The figures circulated elsewhere (41% pooled, median 65% per farm) probably come from the new (stricter-rule) matrix. **Unverified**: the new matrix has not been checked.
    - Bracken puts *C. difficile* at 0.179% of farm reads, about 30x too few to supply those counts. The likely source is 23S rRNA reads from many taxa matching a conserved region, with the SNP check passing at one position, so the counts may reflect natural 23S sequence rather than acquired resistance. **Inference, not tested.**
    - It affects every resistome figure, diversity measure, and side analysis D.

    Handling is Erika's call. The standing decision is no SNP-gene deletion (2026-12-16); four options are listed in record 13.
    """)

# ================================================================== end
md("""
# Reproducibility Note

- Every rule writes one log to `results/logs/`. Keep them with the results.
- After the final run, record the exact environments: `conda list -p <env>` for each folder in `/storage/group/evk5387/default/kenya-amr-2026/conda-envs`.
- This notebook is rebuilt by `build_notebook.py` (same branch) from the code branches, so the code shown always matches a commit. Each update is one commit on `lab-notebook` with a message saying what changed.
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
