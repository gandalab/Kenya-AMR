# Arm 2: AMR++ v4 with MEGARes v4.00, run on the SAME trimmed, host-removed reads as arm 1 (amrpp_v2),
# so differences come from the aligner settings, counting rules and database, not from QC or host removal.
# AMR++ v4 is run as published (Nextflow, --pipeline resistome); Snakemake only stages inputs and collects outputs.

V4 = config.get("amrplusplus_v4", {})
AMRPP4 = f"{R}/resources/amrplusplus_v4"
GF4 = V4.get("min_gene_fraction", 0)
V4OUT = f"{R}/03_resistome_v4" if float(GF4) == 0 else f"{R}/03_resistome_v4_gf{GF4}"


rule get_amrplusplus_v4:
    """Clone AMR++ at the pinned release and its SNP tool at a pinned commit (both need internet: login node)."""
    output:
        main=f"{AMRPP4}/main_AMR++.nf",
        db=f"{AMRPP4}/data/amr/megares_database_v4.00.fasta",
    params:
        repo=V4.get("repo", ""),
        tag=V4.get("tag", ""),
        snp_repo=V4.get("snp_repo", ""),
        snp_commit=V4.get("snp_commit", ""),
        dir=AMRPP4,
    log:
        f"{R}/logs/get_amrplusplus_v4.log",
    shell:
        """
        (rm -rf {params.dir}
         git clone {params.repo} {params.dir}
         git -C {params.dir} checkout {params.tag}
         git -C {params.dir} rev-parse HEAD > {params.dir}/COMMIT_USED
         git clone {params.snp_repo} {params.dir}/bin/AmrPlusPlus_SNP
         git -C {params.dir}/bin/AmrPlusPlus_SNP checkout {params.snp_commit}
         git -C {params.dir}/bin/AmrPlusPlus_SNP rev-parse HEAD >> {params.dir}/COMMIT_USED
         # LOCAL PATCH (documented): use the pinned SNP tool instead of cloning its latest version at run time
         sed -i 's#git clone https://github.com/Microbial-Ecology-Group/AmrPlusPlus_SNP.git#cp -r $baseDir/bin/AmrPlusPlus_SNP .#' \
           {params.dir}/modules/Resistome/resistome.nf
         grep -q 'cp -r $baseDir/bin/AmrPlusPlus_SNP' {params.dir}/modules/Resistome/resistome.nf
         chmod +x {params.dir}/bin/*) > {log} 2>&1
        """


rule amrplusplus_v4_resistome:
    """Run AMR++ v4 --pipeline resistome on arm-1 non-host reads. Nextflow submits its own SLURM jobs."""
    input:
        r1=expand(f"{R}/02_host/{{sample}}.non.host.R1.fastq.gz", sample=SAMPLES),
        r2=expand(f"{R}/02_host/{{sample}}.non.host.R2.fastq.gz", sample=SAMPLES),
        main=rules.get_amrplusplus_v4.output.main,
    output:
        all=f"{V4OUT}/AMR_analytic_matrix.csv",
        snp=f"{V4OUT}/SNPconfirmed_AMR_analytic_matrix.csv",
    params:
        reads=f"{R}/03_resistome_v4/reads",
        out=f"{V4OUT}/nf_out",
        work=f"{R}/03_resistome_v4/nf_work",   # shared, so -resume reuses the alignments from an earlier run
        gf=GF4,
        dir=AMRPP4,
        account=V4.get("slurm_account", "open"),
        partition=V4.get("slurm_partition", "open"),
        samples=" ".join(SAMPLES),
    threads: 2
    resources:
        mem_mb=8000,
        runtime=4320,
    log:
        f"{R}/logs/amrplusplus_v4_resistome.log",
    conda:
        "../envs/amrplusplus_v4.yaml"
    shell:
        """
        set -e
        mkdir -p {params.reads}
        for s in {params.samples}; do
          ln -sf $(realpath {R}/02_host/$s.non.host.R1.fastq.gz) {params.reads}/${{s}}_R1.fastq.gz
          ln -sf $(realpath {R}/02_host/$s.non.host.R2.fastq.gz) {params.reads}/${{s}}_R2.fastq.gz
        done
        printf "process {{ clusterOptions = '--ntasks=1 --nodes=1 --account={params.account} --partition={params.partition}' }}\n" \
          > {params.out}.slurm.config
        # Pin the Python that AMR++ processes call to this conda env's (it has pysam and biopython); a bare
        # "python3" on the SLURM nodes can resolve to a system Python without pysam (failed 2026-12-16).
        PY=$(command -v python3); "$PY" -c "import pysam, Bio, pandas" || {{ echo "conda env python lacks pysam/Bio/pandas" >&2; exit 1; }}
        printf 'env {{ PYTHON3 = "%s" }}\n' "$PY" >> {params.out}.slurm.config
        OUT=$(realpath -m {params.out}); WORK=$(realpath -m {params.work}); READS=$(realpath {params.reads})
        CFG=$(realpath {params.out}.slurm.config)
        (cd {params.dir} && nextflow run main_AMR++.nf -profile local_slurm -c $CFG -work-dir $WORK -resume \
           --pipeline resistome --reads "$READS/*_R{{1,2}}.fastq.gz" --output $OUT --snp Y --min_gene_fraction {params.gf}) > {log} 2>&1
        ALL=$(find $OUT -name 'AMR_*{params.gf}gf_*analytic_matrix.csv' ! -name '*dedup*' | head -n1)
        SNP=$(find $OUT -name 'SNPconfirmed_AMR_*{params.gf}gf_*analytic_matrix.csv' ! -name '*dedup*' | head -n1)
        echo "matrix: $ALL"; echo "SNP-confirmed matrix: $SNP"
        if [ -z "$SNP" ]; then echo "No SNP-confirmed matrix: AMR++ ignores runsnp failures; see .command.err in {params.work}" >&2; exit 1; fi
        cp "$ALL" {output.all}; cp "$SNP" {output.snp}
        """


rule compare_arms:
    """Compare arm 1 (AMR++ v2, MEGARes v2.00) with arm 2 (AMR++ v4, MEGARes v4.00) for the primary decontam variant."""
    input:
        raw1=f"{R}/10_resistome/amrpp_v2/raw_ps.rds",
        raw2=f"{R}/10_resistome/amrpp_v4/raw_ps.rds",
        ps1=f"{R}/10_resistome/amrpp_v2/{config['decontam']['primary']}/decontam_ps.rds",
        ps2=f"{R}/10_resistome/amrpp_v4/{config['decontam']['primary']}/decontam_ps.rds",
        st1=f"{R}/10_resistome/amrpp_v2/{config['decontam']['primary']}/stats/stats_summary.tsv",
        st2=f"{R}/10_resistome/amrpp_v4/{config['decontam']['primary']}/stats/stats_summary.tsv",
        microviz=MICROVIZ,
    output:
        summary=f"{R}/12_arm_comparison/arm_comparison_summary.tsv",
    params:
        outdir=f"{R}/12_arm_comparison",
    log:
        f"{R}/logs/compare_arms.log",
    conda:
        "../envs/r.yaml"
    shell:
        """
        Rscript {RS}/09_compare_arms.R {input.raw1} {input.raw2} {input.ps1} {input.ps2} \
          {input.st1} {input.st2} {params.outdir} > {log} 2>&1
        """
