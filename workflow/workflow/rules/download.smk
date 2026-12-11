# Download raw reads from SRA (start_from: sra). Run accessions are looked up from the BioProject,
# matched to samples by SRA LibraryName (the library_ID K1..K30 in the submission sheet).
# A value in the sra_run column of config/samples.tsv overrides the lookup.

RS_DL = "workflow/scripts"

localrules: sra_runinfo, get_amrplusplus_v2, get_amrplusplus_v4, download_host_genome, install_microviz   # need internet; run on the login node


rule sra_runinfo:
    """Fetch the SRA run table for the BioProject from NCBI E-utilities (needs internet; runs on the login node)."""
    output:
        f"{R}/00_raw/sra_runinfo.csv",
    params:
        bioproject=config["sra"]["bioproject"],
    log:
        f"{R}/logs/sra_runinfo.log",
    conda:
        "../envs/sra.yaml"
    shell:
        "python {RS_DL}/fetch_sra_runinfo.py {params.bioproject} {output} > {log} 2>&1"


rule sra_download:
    input:
        runinfo=f"{R}/00_raw/sra_runinfo.csv",
    output:
        r1=f"{R}/00_raw/{{sample}}_R1.fastq.gz",
        r2=f"{R}/00_raw/{{sample}}_R2.fastq.gz",
    params:
        override=lambda w: SAMPLES_DF.set_index("sample").loc[w.sample, "sra_run"],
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
        RUN="{params.override}"
        if [ -z "$RUN" ]; then
          RUN=$(python {RS_DL}/fetch_sra_runinfo.py --lookup {input.runinfo} {wildcards.sample})
        fi
        mkdir -p {params.tmp}
        (echo "sample {wildcards.sample} -> $RUN"
         prefetch --max-size u -O {params.tmp} $RUN
         fasterq-dump --split-files --threads {threads} -O {params.tmp} {params.tmp}/$RUN
         # Guard against SRA Lite (constant quality scores), which would silently disable Trimmomatic quality trimming
         NQ=$(head -n 40000 {params.tmp}/${{RUN}}_1.fastq | awk 'NR%4==0' | fold -w1 | sort -u | wc -l)
         echo "distinct quality symbols in first 10,000 reads: $NQ"
         if [ "$NQ" -lt 2 ]; then echo "ERROR: $RUN has constant quality scores (SRA Lite?)"; exit 1; fi
         EXP=$(python {RS_DL}/fetch_sra_runinfo.py --spots {input.runinfo} $RUN)
         GOT=$(( $(wc -l < {params.tmp}/${{RUN}}_1.fastq) / 4 ))
         echo "read pairs: expected $EXP, got $GOT"
         if [ "$EXP" != "$GOT" ]; then echo "ERROR: read count mismatch"; exit 1; fi
         pigz -p {threads} -c {params.tmp}/${{RUN}}_1.fastq > {output.r1}
         pigz -p {threads} -c {params.tmp}/${{RUN}}_2.fastq > {output.r2}
         rm -rf {params.tmp}) > {log} 2>&1
        """
