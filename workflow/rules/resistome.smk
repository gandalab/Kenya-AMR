# Resistome: AMR++ v4 with MEGARes v4.00 on the host-removed reads, with SNP confirmation.
# AMR++ is run as published (Nextflow, --pipeline resistome); Nextflow submits its own SLURM jobs.

V4 = config["amrplusplus"]
AMRPP = f"{R}/resources/amrplusplus"
GF = V4["min_gene_fraction"]


rule get_amrplusplus:
    """AMR++ at the pinned release, with its SNP tool at a pinned commit in bin/ (AMR++ uses that copy if present)."""
    output:
        main=f"{AMRPP}/main_AMR++.nf",
        db=f"{AMRPP}/data/amr/megares_database_v4.00.fasta",
        snp=f"{AMRPP}/bin/AmrPlusPlus_SNP/SNP_Verification.py",
    params:
        repo=V4["repo"],
        tag=V4["tag"],
        snp_repo=V4["snp_repo"],
        snp_commit=V4["snp_commit"],
        dir=AMRPP,
    log:
        f"{R}/logs/get_amrplusplus.log",
    shell:
        """
        (rm -rf {params.dir}
         git clone {params.repo} {params.dir}
         git -C {params.dir} checkout {params.tag}
         git clone {params.snp_repo} {params.dir}/bin/AmrPlusPlus_SNP
         git -C {params.dir}/bin/AmrPlusPlus_SNP checkout {params.snp_commit}
         chmod +x {params.dir}/bin/*
         echo "AMR++ $(git -C {params.dir} rev-parse HEAD)"
         echo "SNP tool $(git -C {params.dir}/bin/AmrPlusPlus_SNP rev-parse HEAD)") > {log} 2>&1
        """


rule amrplusplus:
    input:
        r1=expand(f"{R}/03_host_removed/{{sample}}_R1.fastq.gz", sample=SAMPLES),
        r2=expand(f"{R}/03_host_removed/{{sample}}_R2.fastq.gz", sample=SAMPLES),
        main=rules.get_amrplusplus.output.main,
        snp=rules.get_amrplusplus.output.snp,
    output:
        all=f"{R}/05_resistome/AMR_analytic_matrix.csv",
        snp=f"{R}/05_resistome/SNPconfirmed_AMR_analytic_matrix.csv",
    params:
        reads=f"{R}/03_host_removed",
        out=f"{R}/05_resistome/amrplusplus_output",
        work=f"{R}/05_resistome/nextflow_work",
        cfg=f"{R}/05_resistome/slurm.config",
        gf=GF,
        dir=AMRPP,
        account=V4["slurm_account"],
        partition=V4["slurm_partition"],
    threads: 2
    resources:
        mem_mb=8000,
        runtime=2880,
    log:
        f"{R}/logs/amrplusplus.log",
    conda:
        "../envs/amrplusplus.yaml"
    shell:
        """
        exec > {log} 2>&1
        # AMR++ must use this environment's Python on every node (it needs pysam, biopython and pandas)
        PY=$(command -v python3)
        "$PY" -c "import pysam, Bio, pandas"
        printf "process {{ clusterOptions = '--ntasks=1 --nodes=1 --account={params.account} --partition={params.partition}' }}\n" > {params.cfg}
        printf 'env {{ PYTHON3 = "%s" }}\n' "$PY" >> {params.cfg}
        OUT=$(realpath -m {params.out}); WORK=$(realpath -m {params.work})
        READS=$(realpath {params.reads}); CFG=$(realpath {params.cfg})
        rm -rf "$OUT"
        (cd {params.dir} && nextflow run main_AMR++.nf -profile local_slurm -c "$CFG" -work-dir "$WORK" -resume \
           --pipeline resistome --reads "$READS/*_R{{1,2}}.fastq.gz" --output "$OUT" --snp Y --min_gene_fraction {params.gf})
        ALL=$(find "$OUT" -name 'AMR_{params.gf}gf_*analytic_matrix.csv')
        SNP=$(find "$OUT" -name 'SNPconfirmed_AMR_{params.gf}gf_*analytic_matrix.csv')
        echo "matrix: $ALL"; echo "SNP-confirmed matrix: $SNP"
        # AMR++ does not stop when a SNP check fails, so check here
        if [ ! -f "$SNP" ]; then echo "ERROR: no SNP-confirmed matrix; see .command.err files in $WORK"; exit 1; fi
        cp "$ALL" {output.all}
        cp "$SNP" {output.snp}
        """
