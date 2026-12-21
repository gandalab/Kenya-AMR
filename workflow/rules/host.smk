# Cattle read removal.

HOST = config["host"]
HOST_PREFIX = f"{R}/resources/host/host.fa.gz"


rule download_host_genome:
    output:
        f"{R}/resources/host/{HOST['name']}.fna.gz",
    params:
        url=HOST["url"],
        md5=HOST["md5"],
    log:
        f"{R}/logs/download_host_genome.log",
    shell:
        """
        (curl -fL --retry 4 -o {output}.part {params.url}
         echo "{params.md5}  {output}.part" | md5sum -c -
         mv {output}.part {output}) > {log} 2>&1
        """


rule bwa_index_host:
    input:
        rules.download_host_genome.output,
    output:
        multiext(HOST_PREFIX, ".amb", ".ann", ".bwt", ".pac", ".sa"),
    params:
        prefix=HOST_PREFIX,
    resources:
        mem_mb=16000,
        runtime=600,
    log:
        f"{R}/logs/bwa_index_host.log",
    conda:
        "../envs/host.yaml"
    shell:
        "bwa index -p {params.prefix} {input} > {log} 2>&1"


rule remove_host:
    """Align trimmed pairs to the cattle genome; drop a pair when either mate aligns with at least the minimum score.
    Without a minimum, bwa mem reports chance matches of about 20 bp for read pairs, and about 30% of the pairs in
    the ZymoBIOMICS control (no cattle DNA) were removed."""
    input:
        r1=rules.fastp.output.r1,
        r2=rules.fastp.output.r2,
        idx=rules.bwa_index_host.output,
        qc=ancient(rules.qc_gate.output),
        split="workflow/scripts/split_host.awk",
    output:
        r1=f"{R}/03_host_removed/{{sample}}_R1.fastq.gz",
        r2=f"{R}/03_host_removed/{{sample}}_R2.fastq.gz",
        stats=f"{R}/03_host_removed/{{sample}}.host_stats.tsv",
    params:
        prefix=HOST_PREFIX,
        min_score=HOST["min_alignment_score"],
    threads: 16
    resources:
        mem_mb=32000,
        runtime=720,
    log:
        f"{R}/logs/remove_host/{{sample}}.log",
    conda:
        "../envs/host.yaml"
    shell:
        """
        (bwa mem -t {threads} {params.prefix} {input.r1} {input.r2} \
           | awk -v min_score={params.min_score} -v stats={output.stats} -f {input.split} \
           | samtools fastq -@ 4 -n -1 {output.r1} -2 {output.r2} -0 /dev/null -s /dev/null -) 2> {log}
        """
