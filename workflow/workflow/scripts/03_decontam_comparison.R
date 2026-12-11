# Side-by-side summary of decontam variants: gene counts and resistance-type composition.
# Usage: Rscript 03_decontam_comparison.R <out.tsv> <name1,name2,...> <ps1.rds> <ps2.rds> ...
suppressPackageStartupMessages(library(phyloseq))
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]; names <- strsplit(a[2], ",")[[1]]; fps <- a[-(1:2)]
stopifnot(length(names) == length(fps))
rows <- lapply(seq_along(fps), function(i) {
  ps <- readRDS(fps[i])
  bc <- as.character(tax_table(ps)[, "Broadclass"])
  rel <- transform_sample_counts(ps, function(x) x / sum(x))
  mean_rel <- tapply(rowMeans(as(otu_table(rel), "matrix")), bc, sum) * 100   # mean of per-sample %
  pooled <- tapply(taxa_sums(ps), bc, sum) / sum(taxa_sums(ps)) * 100        # pooled reads %
  data.frame(variant = names[i], n_genes = ntaxa(ps), n_samples = nsamples(ps),
             total_counts = sum(taxa_sums(ps)),
             min_sample_counts = min(sample_sums(ps)), max_sample_counts = max(sample_sums(ps)),
             broadclass = names(mean_rel), n_genes_in_class = as.vector(table(bc)[names(mean_rel)]),
             mean_rel_abund_pct = round(as.vector(mean_rel), 2),
             pooled_pct = round(as.vector(pooled[names(mean_rel)]), 2))
})
write.table(do.call(rbind, rows), out, sep = "\t", quote = FALSE, row.names = FALSE)
