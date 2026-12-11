# Decontamination variants for the resistome phyloseq object.
#   none     : controls dropped, nothing removed (reference point)
#   neg_only : Sophia Kenney, SK_repeat/kenyaamr_fullanalysis.R (2024-06-05):
#              SNP-confirmation genes removed, then decontam prevalence on the negative control
#   neg_zymo : Stephanie Bierly, scripts/decontam.R (2023-11-16): decontam prevalence on the negative control,
#              then drug genes seen in the Zymo positive control but absent from the expected Zymo resistome
#              are removed from all samples, then SNP-confirmation genes removed
# In both originals the positive control is labelled "Sample" for decontam, so only K9 is a negative.
# Usage: Rscript 02_decontam.R <raw_ps.rds> <variant> <neg,ids> <pos,ids> <threshold> <snp TRUE/FALSE>
#                <zymo_expected.rds or NA> <out_ps.rds> <out_removed.tsv>
suppressPackageStartupMessages({ library(phyloseq); library(decontam) })
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 9)
ps <- readRDS(a[1]); variant <- a[2]
neg <- strsplit(a[3], ",")[[1]]; pos <- strsplit(a[4], ",")[[1]]
th <- as.numeric(a[5]); snp <- as.logical(a[6]); zymo_fp <- a[7]
out_ps <- a[8]; out_removed <- a[9]

tt <- as.data.frame(as(tax_table(ps), "matrix"))
removed <- data.frame(Gene = character(), Broadclass = character(), step = character())
log_removed <- function(g, step) {
  if (length(g)) removed <<- rbind(removed, data.frame(Gene = g, Broadclass = tt[g, "Broadclass"], step = step))
}
snp_genes <- function(p) {
  m <- as(tax_table(p), "matrix")
  rownames(m)[apply(m, 1, function(r) any(grepl("SNP", r)))]
}
drop_snp <- function(p) {
  g <- snp_genes(p); log_removed(g, "requires_SNP_confirmation")
  prune_taxa(!taxa_names(p) %in% g, p)
}
neg_decontam <- function(p) {
  sample_data(p)$is.neg <- sample_names(p) %in% neg
  cd <- isContaminant(p, method = "prevalence", neg = "is.neg", threshold = th)
  g <- rownames(cd)[which(cd$contaminant)]
  log_removed(g, "decontam_prevalence_negative_control")
  message(length(g), " genes flagged by decontam prevalence (threshold ", th, ")")
  prune_taxa(!taxa_names(p) %in% g, p)
}
farm_only <- function(p) {
  p <- prune_samples(!sample_names(p) %in% c(neg, pos), p)
  prune_taxa(taxa_sums(p) > 0, p)
}

if (variant == "none") {
  out <- farm_only(ps)
} else if (variant == "neg_only") {
  p <- if (snp) drop_snp(ps) else ps
  out <- farm_only(neg_decontam(p))
} else if (variant == "neg_zymo") {
  stopifnot(zymo_fp != "NA", file.exists(zymo_fp))
  zymo <- readRDS(zymo_fp)
  expected <- if (inherits(zymo, "phyloseq")) taxa_names(zymo) else as.character(zymo)
  p <- neg_decontam(ps)
  pos_ps <- prune_samples(sample_names(p) %in% pos, p)
  pos_ps <- prune_taxa(taxa_sums(pos_ps) > 0, pos_ps)
  pos_drugs <- taxa_names(pos_ps)[tax_table(pos_ps)[, "Broadclass"] == "Drugs"]
  g <- setdiff(pos_drugs, expected)
  log_removed(g, "drug_gene_in_positive_control_not_expected_in_zymo")
  message(length(g), " drug genes removed by the Zymo filter")
  p <- prune_taxa(!taxa_names(p) %in% g, p)
  p <- if (snp) drop_snp(p) else p
  out <- farm_only(p)
} else stop("unknown variant: ", variant)

# Keep farm samples with a recorded gender, as the originals did
out <- prune_samples(sample_data(out)$OperatorGender %in% c("Male", "Female"), out)
out <- prune_taxa(taxa_sums(out) > 0, out)
message(variant, ": ", ntaxa(out), " gene groups x ", nsamples(out), " samples")
saveRDS(out, out_ps)
write.table(removed, out_removed, sep = "\t", quote = FALSE, row.names = FALSE)
