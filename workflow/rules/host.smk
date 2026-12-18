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
    """Align trimmed pairs to the cattle genome and keep only pairs where neither mate aligns."""
    input:
        r1=rules.fastp.output.r1,
        r2=rules.fastp.output.r2,
        idx=rules.bwa_index_host.output,
        qc=ancient(rules.qc_gate.output),
    output:
        r1=f"{R}/03_host_removed/{{sample}}_R1.fastq.gz",
        r2=f"{R}/03_host_removed/{{sample}}_R2.fastq.gz",
        idxstats=f"{R}/03_host_removed/{{sample}}.idxstats.tsv",
        kept=f"{R}/03_host_removed/{{sample}}.pairs_kept.txt",
    params:
        prefix=HOST_PREFIX,
        tmp=f"{R}/03_host_removed/{{sample}}.tmp",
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
        (rm -f {params.tmp}*
         bwa mem -t {threads} {params.prefix} {input.r1} {input.r2} \
           | samtools sort -@ {threads} -T {params.tmp}.sort -o {params.tmp}.bam -
         samtools index {params.tmp}.bam
         samtools idxstats {params.tmp}.bam > {output.idxstats}
         samtools view -c -f 76 -F 2304 {params.tmp}.bam > {output.kept}
         samtools view -u -f 12 -F 2304 {params.tmp}.bam \
           | samtools collate -@ 4 -u -O - {params.tmp}.collate \
           | samtools fastq -@ 4 -n -1 {output.r1} -2 {output.r2} -0 /dev/null -s /dev/null -
         rm -f {params.tmp}*) > {log} 2>&1
        """
