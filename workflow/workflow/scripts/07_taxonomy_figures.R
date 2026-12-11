# Microbiome figures: Shannon and Aitchison PCoA for each factor (draft "Figure 3", microbiome version)
# and a phylum-level composition bar per farm.
# Usage: Rscript 07_taxonomy_figures.R <decontam_ps_counts.rds> <config.yaml> <out_dir>
suppressPackageStartupMessages({
  library(phyloseq); library(microViz); library(ggplot2); library(patchwork); library(stringr); library(yaml)
})
a <- commandArgs(trailingOnly = TRUE)
ps <- readRDS(a[1]); cfg <- yaml::read_yaml(a[2]); out <- a[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
f <- cfg$stats$factors
sd <- data.frame(sample_data(ps))
sd[[f$education]] <- factor(sd[[f$education]], levels = cfg$stats$education_order)
sample_data(ps) <- sample_data(sd)
color_palette <- c("#45337d", "#2e6f8f", "#218f8c", "#83a561", "#bfdb81", "#1fa187")
short_color <- c("#38aaac", "#40498d")

alpha <- estimate_richness(ps, measures = "Shannon"); alpha <- cbind(alpha, sd[rownames(alpha), ])
ord <- ps %>% tax_transform("compositional", keep_counts = FALSE) %>% dist_calc("aitchison") %>%
  ord_calc(method = "PCoA")
panels <- list()
for (nm in names(f)) {
  v <- f[[nm]]
  pal <- if (nlevels(factor(alpha[[v]])) > 2) color_palette else short_color
  panels[[paste0(nm, "_a")]] <- ggplot(alpha, aes(.data[[v]], Shannon, color = .data[[v]])) +
    geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.15) + scale_color_manual(values = pal) +
    theme_classic() + theme(legend.position = "none") + labs(x = NULL, y = "Shannon's Diversity Index") +
    scale_x_discrete(labels = function(x) str_wrap(x, 10))
  panels[[paste0(nm, "_b")]] <- ord_plot(ord, color = v, size = 3) +
    stat_ellipse(aes(group = .data[[v]], color = .data[[v]])) + scale_color_manual(values = pal) +
    theme_classic() + labs(color = NULL, title = "PCoA, Aitchison distance")
}
ggsave(file.path(out, "microbiome_alpha_beta.pdf"), wrap_plots(panels, ncol = 2, byrow = TRUE) +
         plot_annotation(tag_levels = "A"), width = 11, height = 13)
p <- comp_barplot(ps, tax_level = "Phylum", n_taxa = 10) + coord_flip() + labs(y = "Relative abundance")
ggsave(file.path(out, "microbiome_phylum_barplot.pdf"), p, width = 9, height = 8)
message("figures written to ", out)
