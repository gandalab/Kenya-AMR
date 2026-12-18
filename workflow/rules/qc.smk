# Read QC before and after trimming, and the manual sign-off that host removal waits for.

import yaml


rule fastqc:
    input:
        lambda w: f"{R}/{'00_raw' if w.stage == 'raw' else '01_trimmed'}/{w.sample}_{w.read}.fastq.gz",
    output:
        html=f"{R}/02_qc/fastqc/{{stage}}/{{sample}}_{{read}}_fastqc.html",
        zip=f"{R}/02_qc/fastqc/{{stage}}/{{sample}}_{{read}}_fastqc.zip",
    wildcard_constraints:
        stage="raw|trimmed",
        read="R1|R2",
    params:
        out=f"{R}/02_qc/fastqc/{{stage}}",
    threads: 4
    resources:
        mem_mb=8000,
        runtime=240,
    log:
        f"{R}/logs/fastqc/{{stage}}_{{sample}}_{{read}}.log",
    conda:
        "../envs/qc.yaml"
    shell:
        "fastqc --threads {threads} --memory 2048 -o {params.out} {input} > {log} 2>&1"


rule multiqc_pretrim:
    input:
        expand(f"{R}/02_qc/fastqc/raw/{{sample}}_{{read}}_fastqc.zip", sample=SAMPLES, read=["R1", "R2"]),
    output:
        f"{R}/02_qc/multiqc_pretrim.html",
    log:
        f"{R}/logs/multiqc_pretrim.log",
    conda:
        "../envs/qc.yaml"
    shell:
        """
        multiqc --force -o {R}/02_qc -n multiqc_pretrim.html -i "Before trimming (raw reads)" \
          {R}/02_qc/fastqc/raw > {log} 2>&1
        """


rule multiqc_posttrim:
    input:
        fastqc=expand(f"{R}/02_qc/fastqc/trimmed/{{sample}}_{{read}}_fastqc.zip", sample=SAMPLES, read=["R1", "R2"]),
        fastp=expand(f"{R}/01_trimmed/{{sample}}.fastp.json", sample=SAMPLES),
    output:
        f"{R}/02_qc/multiqc_posttrim.html",
    log:
        f"{R}/logs/multiqc_posttrim.log",
    conda:
        "../envs/qc.yaml"
    shell:
        """
        multiqc --force -o {R}/02_qc -n multiqc_posttrim.html -i "After trimming (fastp)" \
          {R}/02_qc/fastqc/trimmed {input.fastp} > {log} 2>&1
        """


rule trimming_fingerprint:
    output:
        f"{R}/02_qc/trimming_fingerprint.txt",
    params:
        fp=TRIM_FP,
        settings=TRIM_SETTINGS,
    shell:
        "printf 'fingerprint: %s\\nsettings: %s\\n' '{params.fp}' '{params.settings}' > {output}"


rule qc_gate:
    """Stops here until config/qc_signoff.yaml approves the current trimming settings."""
    input:
        pre=rules.multiqc_pretrim.output,
        post=rules.multiqc_posttrim.output,
        fp=rules.trimming_fingerprint.output,
        signoff=config["qc_signoff"],
    output:
        f"{R}/02_qc/qc_approved.ok",
    run:
        s = yaml.safe_load(open(input.signoff)) or {}
        if s.get("approved") is not True or str(s.get("trimming_fingerprint", "")) != TRIM_FP:
            raise ValueError(
                "\n\nQC CHECKPOINT: read QC is not approved for the current trimming settings.\n"
                f"  1. Compare {input.pre} (before) with {input.post} (after).\n"
                f"  2. Good enough: edit {input.signoff} (approved: true, approved_by, date,\n"
                f"     trimming_fingerprint: {TRIM_FP}) and rerun.\n"
                "  3. Not good enough: change trimming.fastp in config/config.yaml and rerun.\n")
        with open(output[0], "w") as f:
            yaml.safe_dump({k: s.get(k, "") for k in ("approved_by", "date", "trimming_fingerprint", "notes")}, f)
