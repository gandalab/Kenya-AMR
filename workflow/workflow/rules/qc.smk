# Read QC with a manual approval checkpoint (Erika's rule for all projects, 2026-12-13).
#
#   trimming -> FastQC (raw and trimmed) -> MultiQC -> qc_gate -> host removal and everything after it
#
# qc_gate passes only when config/qc_signoff.yaml says approved: true AND its trimming_fingerprint equals the
# fingerprint of the trimming settings now in config.yaml (written to 05_readqc/trimming_fingerprint.txt).
# If the report shows trimming is not good enough: tighten the trimming settings (amrplusplus.trimmomatic, or
# trimming.fastp) or switch trimming.tool in config.yaml, and rerun. Acceptance criteria and decision log (Claude Doc):
# https://claude.ai/artifact/XkvCJpZQQs2iCpDRR8jqxX
# Snakemake retrims (params changed), rebuilds the report, and the gate blocks again until a new sign-off
# carries the new fingerprint. Reports only: nothing here filters reads by itself.

import hashlib
import json

import yaml

RQ = config.get("readqc", {})
_trim_settings = {"tool": TRIM_TOOL,
                  "settings": TRIM.get("fastp", {}) if TRIM_TOOL == "fastp" else AMR["trimmomatic"]}
TRIM_FP = hashlib.md5(json.dumps(_trim_settings, sort_keys=True).encode()).hexdigest()[:12]
FP = TRIM.get("fastp", {})

localrules: trimming_fingerprint, qc_gate


rule fastqc:
    input:
        lambda w: (raw_reads(w)["r1" if w.read == "R1" else "r2"] if w.stage == "raw"
                   else f"{R}/{'01_qc' if w.stage == 'trimmed' else '01_qc_fastp'}/{w.sample}.{'1P' if w.read == 'R1' else '2P'}.fastq.gz"),
    output:
        html=f"{R}/05_readqc/fastqc/{{stage}}/{{sample}}_{{read}}_fastqc.html",
        zip=f"{R}/05_readqc/fastqc/{{stage}}/{{sample}}_{{read}}_fastqc.zip",
    wildcard_constraints:
        stage="raw|trimmed|fastp",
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


rule fastp:
    """NEW alternative trimmer: adapter detection from read-pair overlap plus explicit TruSeq/Nextera sequences."""
    input:
        unpack(raw_reads),
        adapters=FP.get("adapter_fasta", "workflow/resources/adapters_truseq_nextera.fa"),
    output:
        p1=temp(f"{R}/01_qc_fastp/{{sample}}.1P.fastq.gz"),
        p2=temp(f"{R}/01_qc_fastp/{{sample}}.2P.fastq.gz"),
        json=f"{R}/01_qc_fastp/{{sample}}.fastp.json",
        html=f"{R}/01_qc_fastp/{{sample}}.fastp.html",
    params:
        pe="--detect_adapter_for_pe" if FP.get("detect_adapter_for_pe", True) else "",
        polyg="--trim_poly_g" if FP.get("trim_poly_g", True) else "",
        fq=FP.get("cut_front_quality", 3),
        rw=FP.get("cut_right_window", 4),
        rq=FP.get("cut_right_quality", 15),
        minlen=FP.get("length_required", 36),
    threads: 8
    resources:
        mem_mb=16000,
        runtime=240,
    log:
        f"{R}/logs/fastp/{{sample}}.log",
    conda:
        "../envs/fastp.yaml"
    shell:
        """
        fastp -i {input.r1} -I {input.r2} -o {output.p1} -O {output.p2} \
          {params.pe} --adapter_fasta {input.adapters} {params.polyg} \
          --cut_front --cut_front_window_size 1 --cut_front_mean_quality {params.fq} \
          --cut_right --cut_right_window_size {params.rw} --cut_right_mean_quality {params.rq} \
          --length_required {params.minlen} --thread {threads} \
          --json {output.json} --html {output.html} --report_title {wildcards.sample} > {log} 2>&1
        """


rule multiqc_fastp:
    """After-trimming report for fastp, to compare with multiqc_posttrim.html (Trimmomatic)."""
    input:
        fq=expand(f"{R}/05_readqc/fastqc/fastp/{{sample}}_{{read}}_fastqc.zip", sample=SAMPLES, read=["R1", "R2"]),
        js=expand(f"{R}/01_qc_fastp/{{sample}}.fastp.json", sample=SAMPLES),
    output:
        f"{R}/05_readqc/multiqc_posttrim_fastp.html",
    params:
        d=f"{R}/05_readqc",
        jdir=f"{R}/01_qc_fastp",
    log:
        f"{R}/logs/multiqc_fastp.log",
    conda:
        "../envs/qc.yaml"
    shell:
        """
        multiqc --force -o {params.d} -n multiqc_posttrim_fastp.html -i "After trimming (fastp)" \
          {params.d}/fastqc/fastp {params.jdir}/*.fastp.json > {log} 2>&1
        """


rule trimming_fingerprint:
    output:
        f"{R}/05_readqc/trimming_fingerprint.txt",
    params:
        fp=TRIM_FP,
        t=json.dumps(_trim_settings, sort_keys=True),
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
        report=lambda w: [rules.multiqc.output.pre,
                          rules.multiqc_fastp.output[0] if TRIM_TOOL == "fastp" else rules.multiqc.output.post],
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
