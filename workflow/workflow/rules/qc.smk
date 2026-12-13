# Read QC reports (NEW). FastQC on the raw SRA reads and on the host-removed reads that feed AMR++ and Kraken2
# (trimmed reads are temporary, so the host-removed reads stand in for "after trimming"), then one MultiQC report
# that also parses the Trimmomatic logs. Reports only: nothing here filters reads.


rule fastqc:
    input:
        lambda w: (f"{R}/00_raw/{w.sample}_{w.read}.fastq.gz" if w.stage == "raw"
                   else f"{R}/02_host/{w.sample}.non.host.{w.read}.fastq.gz"),
    output:
        html=f"{R}/05_readqc/fastqc/{{stage}}/{{sample}}_{{read}}_fastqc.html",
        zip=f"{R}/05_readqc/fastqc/{{stage}}/{{sample}}_{{read}}_fastqc.zip",
    wildcard_constraints:
        stage="raw|nonhost",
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


rule multiqc:
    input:
        expand(f"{R}/05_readqc/fastqc/{{stage}}/{{sample}}_{{read}}_fastqc.zip",
               stage=["raw", "nonhost"], sample=SAMPLES, read=["R1", "R2"]),
    output:
        f"{R}/05_readqc/multiqc_report.html",
    params:
        d=f"{R}/05_readqc",
        logs=f"{R}/01_qc",
    log:
        f"{R}/logs/multiqc.log",
    conda:
        "../envs/qc.yaml"
    shell:
        "multiqc --force -o {params.d} -n multiqc_report.html {params.d}/fastqc {params.logs} > {log} 2>&1"
