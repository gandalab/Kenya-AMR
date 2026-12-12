# Functional tables (NEW, not in the original analysis). Descriptive only: no tests.
# Usage: Rscript 10_function_tables.R <ko_cpm_unstratified> <metacyc_cpm_unstratified> <genefamilies_cpm_unstratified>
#        <link_pathway_ko> <link_module_ko> <list_pathway> <list_module> <metadata.xlsx> <samples.tsv> <outdir>
# KEGG pathway and module values are sums of KO CPM; a KO in several pathways counts in each. Pathways are the
# reference map IDs (mapNNNNN). UNMAPPED and UNGROUPED rows are kept out of the feature tables and reported in
# mapping_rates.tsv, because a large unmapped share matters for interpreting environmental samples.
suppressMessages({ library(readxl) })
a <- commandArgs(trailingOnly = TRUE)
ko_fp <- a[1]; mc_fp <- a[2]; gf_fp <- a[3]; kp_fp <- a[4]; km_fp <- a[5]; pn_fp <- a[6]; mn_fp <- a[7]
meta_fp <- a[8]; samp_fp <- a[9]; out <- a[10]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

read_h <- function(fp) {
  x <- read.delim(fp, check.names = FALSE, quote = "", comment.char = "")
  names(x)[1] <- "feature"
  names(x)[-1] <- sub("_Abundance.*$", "", names(x)[-1])
  x
}
ko <- read_h(ko_fp); mc <- read_h(mc_fp); gf <- read_h(gf_fp)
samples <- names(ko)[-1]

rate <- function(x, id) { r <- x[x$feature == id, -1, drop = FALSE]; if (nrow(r)) unlist(r) / 1e4 else rep(NA, ncol(x) - 1) }
rates <- data.frame(sample = samples,
  pct_unmapped = round(rate(gf, "UNMAPPED")[samples], 2),
  pct_ko_ungrouped = round(rate(ko, "UNGROUPED")[samples], 2),
  pct_metacyc_unintegrated = round(rate(mc, "UNINTEGRATED")[samples], 2))
write.table(rates, file.path(out, "mapping_rates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

ko <- ko[!ko$feature %in% c("UNMAPPED", "UNGROUPED"), ]
ko$ko <- sub(":.*$", "", ko$feature)
ko$ko_name <- ifelse(grepl(":", ko$feature), sub("^[^:]*: ", "", ko$feature), "")
kom <- as.matrix(ko[, samples]); rownames(kom) <- ko$ko
write.table(cbind(ko = ko$ko, name = ko$ko_name, round(ko[, samples], 4)), file.path(out, "kegg_ko_cpm.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sum_by <- function(link_fp, names_fp, prefix_keep) {
  l <- read.delim(link_fp, header = FALSE, col.names = c("ko", "id"))
  l$ko <- sub("^ko:", "", l$ko); l$id <- sub("^(path|md):", "", l$id)
  l <- l[grepl(prefix_keep, l$id) & l$ko %in% rownames(kom), ]
  n <- read.delim(names_fp, header = FALSE, col.names = c("id", "name"), quote = "")
  n$id <- sub("^(path|md):", "", n$id)
  ids <- sort(unique(l$id))
  m <- t(sapply(ids, function(i) colSums(kom[unique(l$ko[l$id == i]), , drop = FALSE])))
  if (length(ids) == 1) m <- matrix(m, nrow = 1, dimnames = list(ids, samples))
  nko <- sapply(ids, function(i) sum(rowSums(kom[unique(l$ko[l$id == i]), , drop = FALSE]) > 0))
  data.frame(id = ids, name = n$name[match(ids, n$id)], n_ko_detected = nko, round(m[, samples, drop = FALSE], 4),
             check.names = FALSE)
}
pw <- sum_by(kp_fp, pn_fp, "^map")
md <- sum_by(km_fp, mn_fp, "^M")
write.table(pw, file.path(out, "kegg_pathway_cpm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(md, file.path(out, "kegg_module_cpm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

mc <- mc[!mc$feature %in% c("UNMAPPED", "UNINTEGRATED"), ]
mcid <- sub(":.*$", "", mc$feature); mcname <- ifelse(grepl(":", mc$feature), sub("^[^:]*: ", "", mc$feature), "")
write.table(data.frame(id = mcid, name = mcname, round(mc[, samples], 4), check.names = FALSE),
            file.path(out, "metacyc_pathway_cpm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Long table with metadata for covariate comparisons later
met <- as.data.frame(read_excel(meta_fp))
sm <- read.delim(samp_fp, colClasses = "character")
long1 <- function(df, type) {
  data.frame(sample = rep(samples, each = nrow(df)), feature_type = type, feature = rep(df$id, length(samples)),
             name = rep(df$name, length(samples)), cpm = as.vector(as.matrix(df[, samples])))
}
lg <- rbind(long1(pw, "kegg_pathway"), long1(md, "kegg_module"),
            long1(data.frame(id = mcid, name = mcname, mc[, samples], check.names = FALSE), "metacyc_pathway"))
lg <- merge(lg, sm[, c("sample", "role")], by = "sample", all.x = TRUE)
lg <- merge(lg, met, by.x = "sample", by.y = "SampleID", all.x = TRUE)
lg <- merge(lg, rates, by = "sample", all.x = TRUE)
write.table(lg, file.path(out, "function_long_with_metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("samples", length(samples), "KO", nrow(kom), "KEGG pathways", nrow(pw), "modules", nrow(md), "MetaCyc", nrow(mc), "\n")
print(rates)
