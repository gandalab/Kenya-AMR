# Reads kept at each step, and what is in the two controls. Descriptive only.


rule reads_per_step:
    input:
        fastp=expand(f"{R}/01_trimmed/{{sample}}.fastp.json", sample=SAMPLES),
        host=expand(f"{R}/03_host_removed/{{sample}}.host_stats.tsv", sample=SAMPLES),
        k2=expand(f"{R}/04_taxonomy/kraken2/{{sample}}.k2report", sample=SAMPLES),
        amr=rules.amrplusplus.output.snp,
        samples=config["samples"],
    output:
        f"{R}/06_summary/reads_per_step.tsv",
    shell:
        "python workflow/scripts/reads_per_step.py {R} {input.samples} {input.amr} {output}"


rule controls_report:
    """Gene groups and species in K9 and K10, and what decontam would flag. Nothing is removed."""
    input:
        amr=rules.amrplusplus.output.snp,
        samples=config["samples"],
        bracken=expand(f"{R}/04_taxonomy/bracken/{{sample}}.bracken",
                       sample=[config["controls"]["negative"], config["controls"]["positive"]]),
    output:
        report=f"{R}/06_summary/controls_report.md",
        groups=f"{R}/06_summary/resistome_group_counts.tsv",
        neg=f"{R}/06_summary/negative_control_gene_groups.tsv",
        pos=f"{R}/06_summary/positive_control_gene_groups.tsv",
    params:
        neg=config["controls"]["negative"],
        pos=config["controls"]["positive"],
        th=config["controls"]["decontam_threshold"],
        out=f"{R}/06_summary",
    log:
        f"{R}/logs/controls_report.log",
    conda:
        "../envs/r.yaml"
    shell:
        """
        Rscript workflow/scripts/controls_report.R {input.amr} {input.samples} {params.neg} {params.pos} \
          {params.th} {input.bracken} {params.out} > {log} 2>&1
        """
