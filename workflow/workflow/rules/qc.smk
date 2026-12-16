# Read QC with a manual approval checkpoint (Erika's rule for all projects, 2026-12-13).
#
#   trimming -> FastQC (raw and trimmed) -> MultiQC -> qc_gate -> host removal and everything after it
#
# qc_gate passes only when config/qc_signoff.yaml says approved: true AND its trimming_fingerprint equals the
# fingerprint of the trimming settings now in config.yaml (written to 05_readqc/trimming_fingerprint.txt).
# If the report shows trimming is not good enough: tighten amrplusplus.trimmomatic in config.yaml and rerun.
# Snakemake retrims (params changed), rebuilds the report, and the gate blocks again until a new sign-off
# carries the new fingerprint. Reports only: nothing here filters reads by itself.

import hashlib
import json

import yaml

RQ = config.get("readqc", {})
TRIM_FP = hashlib.md5(json.dumps(AMR["trimmomatic"], sort_keys=True).encode()).hexdigest()[:12]

localrules: trimming_fingerprint, qc_gate


rule fastqc:
    input:
        lambda w: (raw_reads(w)["r1" if w.read == "R1" else "r2"] if w.stage == "raw"
                   else f"{R}/01_qc/{w.sample}.{'1P' if w.read == 'R1' else '2P'}.fastq.gz"),
    output:
        html=f"{R}/05_readqc/fastqc/{{stage}}/{{sample}}_{{read}}_fastqc.html",
        zip=f"{R}/05_readqc/fastqc/{{stage}}/{{sample}}_{{read}}_fastqc.zip",
    wildcard_constraints:
        stage="raw|trimmed",
        read="R1|R2",
    params:
        out=lambda w: f"{R}/05_readqc/fastqc/{w.stage}/tmp_{w.sample}_{w.read}",
    threads: 4
    resources:
        mem_mb=8000,
        runtime=240,
    log:
        f"{R}/logs/fastqc/{{stage}}_{{sample}}_{{read}}.log",
    conda:
        "../envs/qc.yaml"
    shell:
        """
        (mkdir -p {params.out}
         fastqc --threads {threads} --memory 2048 -o {params.out} {input}
         mv {params.out}/*_fastqc.html {output.html}
         mv {params.out}/*_fastqc.zip {output.zip}
         rm -rf {params.out}) > {log} 2>&1
        """


rule trimming_fingerprint:
    output:
        f"{R}/05_readqc/trimming_fingerprint.txt",
    params:
        fp=TRIM_FP,
        t=json.dumps(AMR["trimmomatic"], sort_keys=True),
    shell:
        "printf 'fingerprint: %s\\nsettings: %s\\n' '{params.fp}' '{params.t}' > {output}"


rule multiqc:
    """Two reports so trimming can be judged side by side: before (raw FastQC) and after (trimmed FastQC + Trimmomatic)."""
    input:
        fq=expand(f"{R}/05_readqc/fastqc/{{stage}}/{{sample}}_{{read}}_fastqc.zip",
                  stage=["raw", "trimmed"], sample=SAMPLES, read=["R1", "R2"]),
        trim=expand(f"{R}/01_qc/{{sample}}.trimmomatic.stats.log", sample=SAMPLES),
        fp=rules.trimming_fingerprint.output,
    output:
        pre=f"{R}/05_readqc/multiqc_pretrim.html",
        post=f"{R}/05_readqc/multiqc_posttrim.html",
    params:
        d=f"{R}/05_readqc",
        trimdir=f"{R}/01_qc",
    log:
        f"{R}/logs/multiqc.log",
    conda:
        "../envs/qc.yaml"
    shell:
        """
        (multiqc --force -o {params.d} -n multiqc_pretrim.html -i "Before trimming (raw reads)" {params.d}/fastqc/raw
         multiqc --force -o {params.d} -n multiqc_posttrim.html -i "After trimming (Trimmomatic)" \
           {params.d}/fastqc/trimmed {params.trimdir}/*.trimmomatic.stats.log) > {log} 2>&1
        """


rule qc_gate:
    """Manual checkpoint: stops here until the MultiQC report is approved for the current trimming settings."""
    input:
        report=rules.multiqc.output,
        fp=rules.trimming_fingerprint.output,
        signoff=RQ.get("signoff", "config/qc_signoff.yaml"),
    output:
        QC_GATE,
    run:
        s = yaml.safe_load(open(input.signoff)) or {}
        ok = s.get("approved") is True and str(s.get("trimming_fingerprint", "")) == TRIM_FP
        if not ok:
            raise ValueError(
                "\n\nQC CHECKPOINT: read QC is not approved for the current trimming settings.\n"
                f"  1. Open {input.report[0]} (before) and {input.report[1]} (after) and compare them.\n"
                f"  2. If trimming is good enough, edit {input.signoff}: approved: true, approved_by, date,\n"
                f"     trimming_fingerprint: {TRIM_FP}\n"
                "  3. If not, tighten amrplusplus.trimmomatic in config/config.yaml and rerun; the report is\n"
                "     rebuilt and a new sign-off (new fingerprint) is needed.\n")
        with open(output[0], "w") as f:
            f.write(f"approved_by: {s.get('approved_by', '')}\ndate: {s.get('date', '')}\n"
                    f"trimming_fingerprint: {TRIM_FP}\nnotes: {s.get('notes', '')}\n")
