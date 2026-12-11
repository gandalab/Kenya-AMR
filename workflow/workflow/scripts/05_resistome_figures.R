# Resistome figures for the manuscript draft (FO1 numbering).
#   Fig 1  heatmap of class-level relative abundance, row z-scores (scripts/heatmap.R, SAB 2024-01-16)
#   Fig 2  alpha (Shannon) and Aitchison PCoA, all three factors (gender.R, education.R, herdsize-3.R)
#   Fig 3  resistance type composition (plot-with-percents.R)
#   Fig 4  classes within multi-compound resistance (plot-with-percents.R)
#   extra  resistance type by gender, education and herd size (relabund-*-percents.pdf)
# Styling follows the originals; layout is simplified to one file per figure.
# Usage: Rscript 05_resistome_figures.R <decontam_ps.rds> <config.yaml> <out_dir>
suppressPackageStartupMessages({
  library(phyloseq); library(microViz); library(ggplot2); library(dplyr); library(tidyr)
  library(stringr); library(viridis); library(pheatmap); library(patchwork); library(yaml)
})
a <- commandArgs(trailingOnly = TRUE)
ps <- readRDS(a[1]); cfg <- yaml::read_yaml(a[2]); out <- a[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
st <- cfg$stats; f <- st$factors
sd <- data.frame(sample_data(ps))
sd[[f$education]] <- factor(sd[[f$education]], levels = st$education_order)
sample_data(ps) <- sample_data(sd)
color_palette <- c("#45337d", "#2e6f8f", "#218f8c", "#83a561", "#bfdb81", "#1fa187")
short_color <- c("#2e6f8f", "#83a561")
pretty <- function(x) str_replace_all(str_replace(str_replace_all(x, "_", " "), "resistance", ""), "and", "+")

rel <- transform_sample_counts(ps, function(x) x / sum(x))
tt <- as.data.frame(as(tax_table(ps), "matrix"))

# ---------------- Fig 1: heatmap
cls <- rowsum(as(otu_table(rel), "matrix"), tt$Class)
bc <- tt$Broadclass[match(rownames(cls), tt$Class)]
ord <- order(bc, rownames(cls)); cls <- cls[ord, ]; bc <- bc[ord]
z <- t(scale(t(cls)))                       # OTUtable::zscore: per class, across samples
z <- z[apply(z, 1, function(r) all(is.finite(r))), , drop = FALSE]   # flag: constant rows cannot be z-scored
bc <- bc[match(rownames(z), rownames(cls))]
write.table(data.frame(Class = rownames(z), Broadclass = bc, z, check.names = FALSE),
            file.path(out, "fig1_zscores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ann_row <- data.frame(`Resistance Type` = bc, row.names = pretty(rownames(z)), check.names = FALSE)
rownames(z) <- pretty(rownames(z))
ann_col <- data.frame(Gender = sd[[f$gender]], Education = as.character(sd[[f$education]]),
                      row.names = rownames(sd))
colors <- list(
  Gender = c(Male = "#450c54", Female = "#24868EFF"),
  Education = c("Diploma or University degree" = "#eae69e", "Primary Level" = "#bfdb81",
                "Secondary Level" = "#83a561", "Tertiary education" = "#48723e"),
  `Resistance Type` = c(Biocides = "#552F7A", Drugs = "#7C5F98", Metals = "#B09FC1", `Multi-compound` = "#CABED6"))
gaps <- cumsum(table(factor(bc, levels = unique(bc))))[-length(unique(bc))]  # original hard-coded c(9,26,42)
pheatmap(z, annotation_col = ann_col, annotation_row = ann_row, cluster_rows = FALSE,
         annotation_colors = colors, color = viridis(15), gaps_row = gaps, border_color = NA,
         filename = file.path(out, "fig1_heatmap_class_zscore.pdf"), width = 12, height = 12)

# ---------------- Fig 2: alpha and beta for each factor
alpha <- estimate_richness(ps, measures = "Shannon"); alpha <- cbind(alpha, sd[rownames(alpha), ])
ait <- ps %>% tax_transform("compositional", keep_counts = FALSE) %>% dist_calc("aitchison")
ord <- ord_calc(ait, method = "PCoA")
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
ggsave(file.path(out, "fig2_alpha_beta.pdf"), wrap_plots(panels, ncol = 2, byrow = TRUE) +
         plot_annotation(tag_levels = "A"), width = 11, height = 13)

# ---------------- composition helpers (mean of per-sample relative abundance)
comp_by <- function(rank, group = NULL, within = NULL) {
  keep <- if (is.null(within)) TRUE else tt$Broadclass == within
  m <- as(otu_table(rel), "matrix")[keep, , drop = FALSE]
  d <- data.frame(name = tt[keep, rank], m, check.names = FALSE) %>%
    pivot_longer(-name, names_to = "sample", values_to = "ab") %>%
    mutate(group = if (is.null(group)) "All farms" else as.character(sd[sample, group]))
  d %>% group_by(sample, group, name) %>% summarise(ab = sum(ab), .groups = "drop") %>%
    group_by(sample) %>% mutate(ab = ab / sum(ab)) %>%
    group_by(group, name) %>% summarise(ab = mean(ab), .groups = "drop") %>%
    group_by(group) %>% mutate(ab = ab / sum(ab)) %>% ungroup()
}
stack_plot <- function(d, fill_lab, viridis_fill = FALSE) {
  p <- ggplot(d, aes(group, ab, fill = pretty(name))) + geom_col() +
    geom_text(aes(label = ifelse(ab > 0.02, scales::percent(ab, accuracy = 0.1), "")),
              position = position_stack(vjust = 0.5), col = "white", size = 3) +
    scale_y_continuous(labels = scales::percent_format()) + theme_bw() +
    labs(x = NULL, y = "Relative Abundance", fill = fill_lab)
  if (viridis_fill) p + scale_fill_viridis(discrete = TRUE) else p + scale_fill_manual(values = color_palette)
}
ggsave(file.path(out, "fig3_resistance_type.pdf"), stack_plot(comp_by("Broadclass"), "Resistance Type"),
       width = 5, height = 6)
ggsave(file.path(out, "fig4_multicompound_classes.pdf"),
       stack_plot(comp_by("Class", within = "Multi-compound"), "Multi-compound class", TRUE), width = 6, height = 6)
bars <- lapply(names(f), function(nm) stack_plot(comp_by("Broadclass", f[[nm]]), "Resistance Type") +
                 scale_x_discrete(labels = function(x) str_wrap(x, 10)))
ggsave(file.path(out, "relabund_by_factor.pdf"), wrap_plots(bars, ncol = 3, guides = "collect"),
       width = 15, height = 6)
message("figures written to ", out)
