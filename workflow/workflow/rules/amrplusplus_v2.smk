# Read QC, host removal and resistome counting.
# Each shell block reproduces the command in AMR++ v2 main_AmrPlusPlus_v2.nf, so the
# original behaviour (Trimmomatic, BWA-MEM, samtools, ResistomeAnalyzer) is kept. The Kenya run used
# --threshold 0 (amr-submit.sh), set in config amrplusplus.gene_fraction_threshold. Nextflow is not used.

AMR = config["amrplusplus"]
AMRPP = f"{R}/resources/amrplusplus_v2"


rule get_amrplusplus_v2:
    """Clone AMR++ v2 for its MEGARes v2 database, adapter file, helper scripts and resistome binary."""
    output:
        megares=f"{AMRPP}/data/amr/{AMR['megares_fasta']}",
        annot=f"{AMRPP}/data/amr/{AMR['megares_annotation']}",
        adapters=f"{AMRPP}/data/adapters/{AMR['trimmomatic']['adapters']}",
        resistome=f"{AMRPP}/bin/resistome",
        trim_stats=f"{AMRPP}/bin/trimmomatic_stats.py",
        idxstats=f"{AMRPP}/bin/samtools_idxstats.py",
        long_to_wide=f"{AMRPP}/bin/amr_long_to_wide.py",
    params:
        repo=AMR["repo"],
        commit=AMR["commit"],
        dir=AMRPP,
    log:
        f"{R}/logs/get_amrplusplus_v2.log",
    shell:
        """
        (rm -rf {params.dir}
         git clone {params.repo} {params.dir}
         git -C {params.dir} checkout {params.commit}
         git -C {params.dir} rev-parse HEAD > {params.dir}/COMMIT_USED
         chmod +x {params.dir}/bin/*) > {log} 2>&1
        """


rule trimmomatic:
    input:
        unpack(raw_reads),
        adapters=rules.get_amrplusplus_v2.output.adapters,
    output:
        p1=temp(f"{R}/01_qc/{{sample}}.1P.fastq.gz"),
        p2=temp(f"{R}/01_qc/{{sample}}.2P.fastq.gz"),
        u1=temp(f"{R}/01_qc/{{sample}}.1U.fastq.gz"),
        u2=temp(f"{R}/01_qc/{{sample}}.2U.fastq.gz"),
        stats=f"{R}/01_qc/{{sample}}.trimmomatic.stats.log",
    params:
        t=AMR["trimmomatic"],
    threads: 8
    resources:
        mem_mb=16000,
        runtime=240,
    conda:
        "../envs/amrplusplus_v2.yaml"
    shell:
        """
        trimmomatic PE -threads {threads} \
          {input.r1} {input.r2} {output.p1} {output.u1} {output.p2} {output.u2} \
          ILLUMINACLIP:{input.adapters}:{params.t[illuminaclip]} \
          LEADING:{params.t[leading]} TRAILING:{params.t[trailing]} \
          SLIDINGWINDOW:{params.t[slidingwindow]} MINLEN:{params.t[minlen]} \
          2> {output.stats}
        """


rule trimmomatic_stats:
    input:
        logs=expand(f"{R}/01_qc/{{sample}}.trimmomatic.stats.log", sample=SAMPLES),
        script=rules.get_amrplusplus_v2.output.trim_stats,
    output:
        f"{R}/01_qc/trimmomatic_stats.tsv",
    conda:
        "../envs/amrplusplus_v2.yaml"
    shell:
        "python3 {input.script} -i {input.logs} -o {output}"


HOST = AMR["host"]


rule download_host_genome:
    """Download the pinned cattle reference and verify its MD5 (original holstein.fa could not be recovered)."""
    output:
        f"{R}/resources/host/{HOST['name']}.fna.gz",
    params:
        url=HOST["url"],
        md5=HOST["md5"],
    resources:
        runtime=120,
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
        multiext(f"{R}/resources/host/host.fa.gz", ".amb", ".ann", ".bwt", ".pac", ".sa"),
    params:
        prefix=f"{R}/resources/host/host.fa.gz",
    resources:
        mem_mb=16000,
        runtime=600,
    log:
        f"{R}/logs/bwa_index_host.log",
    conda:
        "../envs/amrplusplus_v2.yaml"
    shell:
        "bwa index -p {params.prefix} {input} > {log} 2>&1"


rule remove_host:
    """bwa mem to host, keep unmapped (-f 4), convert to FASTQ: AlignReadsToHost + RemoveHostDNA + NonHostReads."""
    input:
        p1=f"{R}/01_qc/{{sample}}.1P.fastq.gz",
        p2=f"{R}/01_qc/{{sample}}.2P.fastq.gz",
        idx=rules.bwa_index_host.output,
        qc=ancient(QC_GATE) if QC_GATE_ON else [],   # manual read-QC checkpoint (qc.smk); ancient: approving never reruns this
    output:
        r1=f"{R}/02_host/{{sample}}.non.host.R1.fastq.gz",
        r2=f"{R}/02_host/{{sample}}.non.host.R2.fastq.gz",
        idxstats=f"{R}/02_host/{{sample}}.samtools.idxstats",
    params:
        prefix=f"{R}/resources/host/host.fa.gz",
        tmp=lambda w: f"{R}/02_host/{w.sample}",
    threads: 16
    resources:
        mem_mb=32000,
        runtime=720,
    log:
        f"{R}/logs/remove_host/{{sample}}.log",
    conda:
        "../envs/amrplusplus_v2.yaml"
    shell:
        """
        (bwa mem -t {threads} {params.prefix} {input.p1} {input.p2} \
           | samtools view -bS - | samtools sort -@ {threads} -o {params.tmp}.host.sorted.bam
         samtools index {params.tmp}.host.sorted.bam
         samtools idxstats {params.tmp}.host.sorted.bam > {output.idxstats}
         samtools view -h -f 4 -b {params.tmp}.host.sorted.bam -o {params.tmp}.removed.bam
         bedtools bamtofastq -i {params.tmp}.removed.bam -fq {params.tmp}.R1.fastq -fq2 {params.tmp}.R2.fastq
         gzip -c {params.tmp}.R1.fastq > {output.r1}
         gzip -c {params.tmp}.R2.fastq > {output.r2}
         rm -f {params.tmp}.host.sorted.bam* {params.tmp}.removed.bam {params.tmp}.R?.fastq) > {log} 2>&1
        """


rule host_removal_stats:
    input:
        stats=expand(f"{R}/02_host/{{sample}}.samtools.idxstats", sample=SAMPLES),
        script=rules.get_amrplusplus_v2.output.idxstats,
    output:
        f"{R}/02_host/host_removal_stats.tsv",
    conda:
        "../envs/amrplusplus_v2.yaml"
    shell:
        "python3 {input.script} -i {input.stats} -o {output}"


rule bwa_index_megares:
    input:
        rules.get_amrplusplus_v2.output.megares,
    output:
        multiext(f"{AMRPP}/data/amr/{AMR['megares_fasta']}", ".amb", ".ann", ".bwt", ".pac", ".sa"),
    log:
        f"{R}/logs/bwa_index_megares.log",
    conda:
        "../envs/amrplusplus_v2.yaml"
    shell:
        "bwa index {input} > {log} 2>&1"


rule align_megares:
    """AlignToAMR: bwa mem to MEGARes v2, plus the samtools rmdup copy AMR++ v2 also made."""
    input:
        r1=rules.remove_host.output.r1,
        r2=rules.remove_host.output.r2,
        ref=rules.get_amrplusplus_v2.output.megares,
        idx=rules.bwa_index_megares.output,
    output:
        sam=temp(f"{R}/03_resistome/{{sample}}.amr.alignment.sam"),
        dedup=temp(f"{R}/03_resistome/{{sample}}.amr.alignment.dedup.sam"),
    params:
        tmp=lambda w: f"{R}/03_resistome/{w.sample}.amr.alignment",
    threads: 8
    resources:
        mem_mb=16000,
        runtime=240,
    log:
        f"{R}/logs/align_megares/{{sample}}.log",
    conda:
        "../envs/amrplusplus_v2.yaml"
    shell:
        r"""
        (bwa mem {input.ref} {input.r1} {input.r2} -t {threads} -R '@RG\tID:{wildcards.sample}\tSM:{wildcards.sample}' > {output.sam}
         samtools view -S -b {output.sam} > {params.tmp}.bam
         samtools sort -n {params.tmp}.bam -o {params.tmp}.sorted.bam
         samtools fixmate {params.tmp}.sorted.bam {params.tmp}.sorted.fix.bam
         samtools sort {params.tmp}.sorted.fix.bam -o {params.tmp}.sorted.fix.sorted.bam
         samtools rmdup -S {params.tmp}.sorted.fix.sorted.bam {params.tmp}.dedup.bam
         samtools view -h -o {output.dedup} {params.tmp}.dedup.bam
         rm -f {params.tmp}.bam {params.tmp}.sorted*.bam {params.tmp}.dedup.bam) > {log} 2>&1
        """


rule resistome:
    """RunResistome (kind=all) / SamDedupRunResistome (kind=dedup): ResistomeAnalyzer at the gene-fraction threshold."""
    input:
        sam=lambda w: f"{R}/03_resistome/{w.sample}.amr.alignment{'.dedup' if w.kind == 'dedup' else ''}.sam",
        ref=rules.get_amrplusplus_v2.output.megares,
        annot=rules.get_amrplusplus_v2.output.annot,
        bin=rules.get_amrplusplus_v2.output.resistome,
    output:
        gene=f"{R}/03_resistome/{{kind}}/counts/{{sample}}.gene.tsv",
    wildcard_constraints:
        kind="all|dedup",
    params:
        t=AMR["gene_fraction_threshold"],
        d=lambda w: f"{R}/03_resistome/{w.kind}/counts/{w.sample}",
    log:
        f"{R}/logs/resistome/{{kind}}_{{sample}}.log",
    shell:
        """
        {input.bin} -ref_fp {input.ref} -annot_fp {input.annot} -sam_fp {input.sam} \
          -gene_fp {output.gene} -group_fp {params.d}.group.tsv -mech_fp {params.d}.mechanism.tsv \
          -class_fp {params.d}.class.tsv -type_fp {params.d}.type.tsv -t {params.t} > {log} 2>&1
        """


rule amr_long_to_wide:
    input:
        genes=lambda w: expand(f"{R}/03_resistome/{w.kind}/counts/{{sample}}.gene.tsv", sample=SAMPLES),
        script=rules.get_amrplusplus_v2.output.long_to_wide,
    output:
        f"{R}/03_resistome/{{kind}}/AMR_analytic_matrix.csv",
    wildcard_constraints:
        kind="all|dedup",
    conda:
        "../envs/amrplusplus_v2.yaml"
    shell:
        "python3 {input.script} -i {input.genes} -o {output}"
