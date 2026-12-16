# Resistome: AMR++ matrix -> phyloseq -> decontam variants -> statistics and figures.
# R scripts take plain command-line arguments so they can also be run by hand.

RS = "workflow/scripts"


rule amr_phyloseq:
    """data-wrangling.R + generate-phyloseq.R: collapse MEGARes headers to gene groups and build phyloseq."""
    input:
        matrix=lambda w: amr_matrix(w.arm),
        meta=config["existing"]["metadata_xlsx"],
        microviz=MICROVIZ,
    output:
        counts=f"{R}/10_resistome/{{arm}}/countmatrix_cleaned.tsv",
        genes=f"{R}/10_resistome/{{arm}}/geneinfo.tsv",
        ps=f"{R}/10_resistome/{{arm}}/raw_ps.rds",
    params:
        samples=",".join(SAMPLES),
    log:
        f"{R}/logs/amr_phyloseq/{{arm}}.log",
    conda:
        "../envs/r.yaml"
    shell:
        """
        Rscript {RS}/01_amr_to_phyloseq.R {input.matrix} {input.meta} {params.samples} \
          {output.counts} {output.genes} {output.ps} > {log} 2>&1
        """


rule zymo_expected_from_matrix:
    """NOT ORIGINAL: build the expected Zymo gene-group list from an AMR++ matrix of sequenced Zymo standards."""
    input:
        matrix=config["decontam"].get("zymo_expected_matrix") or [],
        microviz=MICROVIZ,
    output:
        f"{R}/10_resistome/zymo_expected_from_matrix.rds",
    log:
        f"{R}/logs/zymo_expected_from_matrix.log",
    conda:
        "../envs/r.yaml"
    shell:
        "Rscript {RS}/08_zymo_expected.R {input.matrix} {output} > {log} 2>&1"


rule decontam:
    input:
        ps=rules.amr_phyloseq.output.ps,
        zymo=lambda w: [zymo_expected()] if w.variant == "neg_zymo" and zymo_expected() else [],
        microviz=MICROVIZ,
    output:
        ps=f"{R}/10_resistome/{{arm}}/{{variant}}/decontam_ps.rds",
        removed=f"{R}/10_resistome/{{arm}}/{{variant}}/removed_genes.tsv",
    params:
        neg=",".join(config["controls"]["negative"]),
        pos=",".join(config["controls"]["positive"]),
        th=config["decontam"]["threshold"],
        # v4 SNP-confirmed counts are kept as confirmed (final analysis, 2026-12-16); otherwise drop SNP-confirmation genes
        snp=lambda w: "FALSE" if (w.arm == "amrpp_v4" and config["amrplusplus_v4"]["use_snp_confirmed_matrix"])
                      else ("TRUE" if config["decontam"]["remove_snp_confirmation_genes"] else "FALSE"),
        zymo=zymo_expected() or "NA",
    log:
        f"{R}/logs/decontam/{{arm}}_{{variant}}.log",
    conda:
        "../envs/r.yaml"
    shell:
        """
        Rscript {RS}/02_decontam.R {input.ps} {wildcards.variant} {params.neg} {params.pos} \
          {params.th} {params.snp} {params.zymo} {output.ps} {output.removed} > {log} 2>&1
        """


rule decontam_comparison:
    input:
        raw=rules.amr_phyloseq.output.ps,
        variants=lambda w: expand(f"{R}/10_resistome/{w.arm}/{{variant}}/decontam_ps.rds", variant=decontam_variants()),
        microviz=MICROVIZ,
    output:
        f"{R}/10_resistome/{{arm}}/decontam_comparison.tsv",
    params:
        names=",".join(decontam_variants()),
    log:
        f"{R}/logs/decontam_comparison/{{arm}}.log",
    conda:
        "../envs/r.yaml"
    shell:
        "Rscript {RS}/03_decontam_comparison.R {output} {params.names} {input.variants} > {log} 2>&1"


rule resistome_stats:
    input:
        ps=f"{R}/10_resistome/{{arm}}/{{variant}}/decontam_ps.rds",
        microviz=MICROVIZ,
    output:
        summary=f"{R}/10_resistome/{{arm}}/{{variant}}/stats/stats_summary.tsv",
        alpha=f"{R}/10_resistome/{{arm}}/{{variant}}/stats/alpha_per_sample.tsv",
        composition=f"{R}/10_resistome/{{arm}}/{{variant}}/stats/composition_percentages.tsv",
    params:
        outdir=lambda w: f"{R}/10_resistome/{w.arm}/{w.variant}/stats",
        cfg="config/config.yaml",
    log:
        f"{R}/logs/resistome_stats/{{arm}}_{{variant}}.log",
    conda:
        "../envs/r.yaml"
    shell:
        "Rscript {RS}/04_diversity_stats.R {input.ps} {params.cfg} {params.outdir} resistome > {log} 2>&1"


rule resistome_figures:
    input:
        ps=f"{R}/10_resistome/{{arm}}/{{variant}}/decontam_ps.rds",
        meta=config["existing"]["metadata_xlsx"],
        microviz=MICROVIZ,
    output:
        heat=f"{R}/10_resistome/{{arm}}/{{variant}}/figures/fig1_heatmap_class_zscore.pdf",
        zs=f"{R}/10_resistome/{{arm}}/{{variant}}/figures/fig1_zscores.tsv",
        fig2=f"{R}/10_resistome/{{arm}}/{{variant}}/figures/fig2_alpha_beta.pdf",
        fig3=f"{R}/10_resistome/{{arm}}/{{variant}}/figures/fig3_resistance_type.pdf",
        fig4=f"{R}/10_resistome/{{arm}}/{{variant}}/figures/fig4_multicompound_classes.pdf",
        bars=f"{R}/10_resistome/{{arm}}/{{variant}}/figures/relabund_by_factor.pdf",
    params:
        outdir=lambda w: f"{R}/10_resistome/{w.arm}/{w.variant}/figures",
        cfg="config/config.yaml",
    log:
        f"{R}/logs/resistome_figures/{{arm}}_{{variant}}.log",
    conda:
        "../envs/r.yaml"
    shell:
        "Rscript {RS}/05_resistome_figures.R {input.ps} {params.cfg} {params.outdir} > {log} 2>&1"
