import pandas as pd

R = config["results_dir"]
TRIM = config.get("trimming", {"tool": "trimmomatic", "compare_fastp": False})
TRIM_TOOL = TRIM.get("tool", "trimmomatic")
FASTP_ON = TRIM_TOOL == "fastp" or TRIM.get("compare_fastp", False)


def trimmed_reads(wildcards):
    """Trimmed read pairs that feed host removal: Trimmomatic (01_qc, ORIGINAL) or fastp (01_qc_fastp, NEW)."""
    d = "01_qc_fastp" if TRIM_TOOL == "fastp" else "01_qc"
    return {"p1": f"{R}/{d}/{wildcards.sample}.1P.fastq.gz", "p2": f"{R}/{d}/{wildcards.sample}.2P.fastq.gz"}
MICROVIZ = f"{R}/resources/microviz_0.10.7.ok"   # made by rule install_microviz (report.smk)
QC_GATE = f"{R}/05_readqc/qc_approved.ok"         # made by rule qc_gate (qc.smk) after Erika signs off the read QC
QC_GATE_ON = config.get("readqc", {}).get("gate", True)
START = config["start_from"]
assert START in ("sra", "fastq", "amr_matrix"), "start_from must be sra, fastq or amr_matrix"

SAMPLES_DF = pd.read_csv(config["samples"], sep="\t", dtype=str).fillna("")
SAMPLES = SAMPLES_DF["sample"].tolist()

wildcard_constraints:
    sample="K[0-9]+",
    variant="none|neg_only|neg_zymo",
    arm="amrpp_v2|amrpp_v4",


def snum(sample):
    """Illumina S number equals the K number on this run (K10 -> S10)."""
    return sample.lstrip("K")


def raw_reads(wildcards):
    """Raw paired reads: downloaded from SRA or read from disk."""
    if START == "sra":
        return {
            "r1": f"{R}/00_raw/{wildcards.sample}_R1.fastq.gz",
            "r2": f"{R}/00_raw/{wildcards.sample}_R2.fastq.gz",
        }
    d = config["raw_fastq"]
    fmt = dict(sample=wildcards.sample, snum=snum(wildcards.sample))
    return {
        "r1": f"{d['dir']}/" + d["r1_pattern"].format(**fmt),
        "r2": f"{d['dir']}/" + d["r2_pattern"].format(**fmt),
    }


def arms():
    """Resistome arms: amrpp_v2 = original replication; amrpp_v4 = AMR++ v4 / MEGARes v4 on the same non-host reads."""
    a = ["amrpp_v2"]
    if START != "amr_matrix" and config.get("amrplusplus_v4", {}).get("enabled", False):
        a.append("amrpp_v4")
    return a


def amr_matrix(arm="amrpp_v2"):
    if arm == "amrpp_v4":
        v4 = config["amrplusplus_v4"]
        name = "SNPconfirmed_AMR_analytic_matrix.csv" if v4["use_snp_confirmed_matrix"] else "AMR_analytic_matrix.csv"
        gf = v4.get("min_gene_fraction", 0)
        d = f"{R}/03_resistome_v4" if float(gf) == 0 else f"{R}/03_resistome_v4_gf{gf}"
        return f"{d}/{name}"
    if START == "amr_matrix":
        return config["existing"]["amr_matrix"]
    kind = "dedup" if config["amrplusplus"]["use_deduplicated_matrix"] else "all"
    return f"{R}/03_resistome/{kind}/AMR_analytic_matrix.csv"


def bracken_biom():
    if START == "amr_matrix":
        return config["existing"]["bracken_biom"]
    return f"{R}/04_taxonomy/bracken.biom"


_NOTED = []


def decontam_variants():
    v = list(config["decontam"]["variants"])
    if "neg_zymo" in v and not zymo_expected():
        if not _NOTED:
            print("NOTE: neg_zymo skipped because neither decontam.zymo_expected_rds nor zymo_expected_matrix is set.")
            _NOTED.append(1)
        v.remove("neg_zymo")
    return v


def zymo_expected():
    """Expected Zymo gene list: the original rds if set, else one built from a Zymo AMR++ matrix, else None."""
    d = config["decontam"]
    if d.get("zymo_expected_rds"):
        return d["zymo_expected_rds"]
    if d.get("zymo_expected_matrix"):
        return f"{R}/10_resistome/zymo_expected_from_matrix.rds"
    return None


def all_targets():
    t = []
    for a in arms():
        for v in decontam_variants():
            t += [
                f"{R}/10_resistome/{a}/{v}/decontam_ps.rds",
                f"{R}/10_resistome/{a}/{v}/stats/stats_summary.tsv",
                f"{R}/10_resistome/{a}/{v}/figures/fig1_heatmap_class_zscore.pdf",
            ]
        t.append(f"{R}/10_resistome/{a}/decontam_comparison.tsv")
    if "amrpp_v4" in arms():
        t.append(f"{R}/12_arm_comparison/arm_comparison_summary.tsv")
    t += [
        f"{R}/20_taxonomy/stats/stats_summary.tsv",
        f"{R}/20_taxonomy/figures/microbiome_alpha_beta.pdf",
        f"{R}/99_report/session_info.txt",
    ]
    if START != "amr_matrix" and config.get("function", {}).get("enabled", False):
        t += [f"{R}/30_function/tables/function_long_with_metadata.tsv"]
    if START != "amr_matrix":
        t += [f"{R}/01_qc/trimmomatic_stats.tsv", f"{R}/02_host/host_removal_stats.tsv",
              f"{R}/05_readqc/multiqc_pretrim.html", f"{R}/05_readqc/multiqc_posttrim.html"]
        if FASTP_ON:
            t += [f"{R}/05_readqc/multiqc_posttrim_fastp.html"]
    return t
