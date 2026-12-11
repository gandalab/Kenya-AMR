# Microbiome: Bracken BIOM -> phyloseq -> bacterial filter -> decontam -> statistics and figures.


rule taxonomy_phyloseq:
    """taxonomy/R/scripts/create-psobj.R + decontam.R."""
    input:
        biom=bracken_biom(),
        meta=config["existing"]["metadata_xlsx"],
        microviz=MICROVIZ,
    output:
        raw=f"{R}/20_taxonomy/raw_ps.rds",
        ps=f"{R}/20_taxonomy/decontam_ps_counts.rds",
        removed=f"{R}/20_taxonomy/removed_taxa.tsv",
    params:
        samples=",".join(SAMPLES),
        neg=",".join(config["controls"]["negative"]),
        pos=",".join(config["controls"]["positive"]),
        kingdom=config["taxonomy_filter"]["kingdom"],
        minab=config["taxonomy_filter"]["min_mean_rel_abundance"],
        th=config["decontam"]["threshold"],
    log:
        f"{R}/logs/taxonomy_phyloseq.log",
    conda:
        "../envs/r.yaml"
    shell:
        """
        Rscript {RS}/06_taxonomy_phyloseq.R {input.biom} {input.meta} {params.samples} {params.neg} \
          {params.pos} {params.kingdom} {params.minab} {params.th} \
          {output.raw} {output.ps} {output.removed} > {log} 2>&1
        """


rule taxonomy_stats:
    input:
        ps=rules.taxonomy_phyloseq.output.ps,
        microviz=MICROVIZ,
    output:
        summary=f"{R}/20_taxonomy/stats/stats_summary.tsv",
        alpha=f"{R}/20_taxonomy/stats/alpha_per_sample.tsv",
        composition=f"{R}/20_taxonomy/stats/composition_percentages.tsv",
    params:
        outdir=f"{R}/20_taxonomy/stats",
        cfg="config/config.yaml",
    log:
        f"{R}/logs/taxonomy_stats.log",
    conda:
        "../envs/r.yaml"
    shell:
        "Rscript {RS}/04_diversity_stats.R {input.ps} {params.cfg} {params.outdir} taxonomy > {log} 2>&1"


rule taxonomy_figures:
    input:
        ps=rules.taxonomy_phyloseq.output.ps,
        microviz=MICROVIZ,
    output:
        f"{R}/20_taxonomy/figures/microbiome_alpha_beta.pdf",
        f"{R}/20_taxonomy/figures/microbiome_phylum_barplot.pdf",
    params:
        outdir=f"{R}/20_taxonomy/figures",
        cfg="config/config.yaml",
    log:
        f"{R}/logs/taxonomy_figures.log",
    conda:
        "../envs/r.yaml"
    shell:
        "Rscript {RS}/07_taxonomy_figures.R {input.ps} {params.cfg} {params.outdir} > {log} 2>&1"
