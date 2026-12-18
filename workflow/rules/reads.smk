# Raw reads from SRA, then trimming.


rule sra_download:
    """Download one run; check its read count and that its quality scores are real (not SRA Lite)."""
    output:
        r1=f"{R}/00_raw/{{sample}}_R1.fastq.gz",
        r2=f"{R}/00_raw/{{sample}}_R2.fastq.gz",
    params:
        run=lambda w: SAMPLES_DF.loc[w.sample, "sra_run"],
        pairs=lambda w: SAMPLES_DF.loc[w.sample, "read_pairs"],
        tmp=lambda w: f"{R}/00_raw/tmp_{w.sample}",
    threads: 6
    resources:
        mem_mb=8000,
        runtime=240,
    log:
        f"{R}/logs/sra_download/{{sample}}.log",
    conda:
        "../envs/sra.yaml"
    shell:
        """
        (mkdir -p {params.tmp}
         prefetch --max-size u -O {params.tmp} {params.run}
         fasterq-dump --split-files --threads {threads} -O {params.tmp} {params.tmp}/{params.run}
         NQ=$(awk 'NR%4==0 && NR<=40000' {params.tmp}/{params.run}_1.fastq | fold -w1 | sort -u | wc -l)
         if [ "$NQ" -lt 2 ]; then echo "ERROR: constant quality scores (SRA Lite?)"; exit 1; fi
         GOT=$(( $(wc -l < {params.tmp}/{params.run}_1.fastq) / 4 ))
         echo "read pairs: expected {params.pairs}, got $GOT"
         if [ "$GOT" != "{params.pairs}" ]; then echo "ERROR: read count mismatch"; exit 1; fi
         pigz -p {threads} -c {params.tmp}/{params.run}_1.fastq > {output.r1}
         pigz -p {threads} -c {params.tmp}/{params.run}_2.fastq > {output.r2}
         rm -rf {params.tmp}) > {log} 2>&1
        """


rule fastp:
    """Adapter, poly-G, quality and length trimming of the raw read pairs."""
    input:
        r1=rules.sra_download.output.r1,
        r2=rules.sra_download.output.r2,
        adapters=FP["adapter_fasta"],
    output:
        r1=temp(f"{R}/01_trimmed/{{sample}}_R1.fastq.gz"),
        r2=temp(f"{R}/01_trimmed/{{sample}}_R2.fastq.gz"),
        json=f"{R}/01_trimmed/{{sample}}.fastp.json",
        html=f"{R}/01_trimmed/{{sample}}.fastp.html",
    params:
        pe="--detect_adapter_for_pe" if FP["detect_adapter_for_pe"] else "",
        polyg="--trim_poly_g" if FP["trim_poly_g"] else "",
        fq=FP["cut_front_quality"],
        rw=FP["cut_right_window"],
        rq=FP["cut_right_quality"],
        minlen=FP["length_required"],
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
        fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} \
          {params.pe} --adapter_fasta {input.adapters} {params.polyg} \
          --cut_front --cut_front_window_size 1 --cut_front_mean_quality {params.fq} \
          --cut_right --cut_right_window_size {params.rw} --cut_right_mean_quality {params.rq} \
          --length_required {params.minlen} --thread {threads} \
          --json {output.json} --html {output.html} --report_title {wildcards.sample} > {log} 2>&1
        """
