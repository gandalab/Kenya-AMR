# Compare resistome arm 1 (AMR++ v2 + MEGARes v2.00, original replication) with arm 2 (AMR++ v4 + MEGARes v4.00),
# both run on the same non-host reads and decontaminated the same way.
# Usage: Rscript 09_compare_arms.R <raw1.rds> <raw2.rds> <ps1.rds> <ps2.rds> <stats1.tsv> <stats2.tsv> <out_dir>
suppressPackageStartupMessages({ library(phyloseq); library(vegan) })
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 7)
raw <- list(v2 = readRDS(a[1]), v4 = readRDS(a[2]))
ps <- list(v2 = readRDS(a[3]), v4 = readRDS(a[4]))
st <- list(v2 = read.delim(a[5]), v4 = read.delim(a[6]))
out <- a[7]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
wt <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)
otu <- function(p) { m <- as(otu_table(p), "matrix"); if (!taxa_are_rows(p)) m <- t(m); m }

# 1. Per-sample totals and detected gene groups (before decontam)
smp <- intersect(sample_names(raw$v2), sample_names(raw$v4))
tot <- data.frame(sample = smp,
                  counts_v2 = colSums(otu(raw$v2))[smp], counts_v4 = colSums(otu(raw$v4))[smp],
                  groups_v2 = colSums(otu(raw$v2) > 0)[smp], groups_v4 = colSums(otu(raw$v4) > 0)[smp])
tot$count_ratio_v4_v2 <- round(tot$counts_v4 / tot$counts_v2, 3)
wt(tot, "per_sample_totals.tsv")

# 2. Composition at each annotation level (after decontam): mean per-sample relative abundance, %
comp <- function(p, rank) {
  m <- otu(p); rel <- sweep(m, 2, pmax(colSums(m), 1), "/")
  lab <- as.character(as(tax_table(p), "matrix")[rownames(m), rank])
  agg <- rowsum(rel, lab); data.frame(name = rownames(agg), pct = 100 * rowMeans(agg))
}
lv <- do.call(rbind, lapply(c("Broadclass", "Class", "Mechanism"), function(r) {
  x <- merge(comp(ps$v2, r), comp(ps$v4, r), by = "name", all = TRUE, suffixes = c("_v2", "_v4"))
  x[is.na(x)] <- 0; x$diff_v4_minus_v2 <- x$pct_v4 - x$pct_v2; cbind(level = r, x)
}))
lv[, 3:5] <- round(lv[, 3:5], 2)
wt(lv[order(lv$level, -abs(lv$diff_v4_minus_v2)), ], "composition_by_level.tsv")

# 3. Gene groups shared between database versions (names can change between MEGARes v2 and v4)
g2 <- taxa_names(ps$v2); g4 <- taxa_names(ps$v4); sh <- intersect(g2, g4)
cor_shared <- if (length(sh) > 2) cor(rowSums(otu(ps$v2))[sh], rowSums(otu(ps$v4))[sh], method = "spearman") else NA

# 4. Alpha diversity agreement (Shannon, same samples)
smp2 <- intersect(sample_names(ps$v2), sample_names(ps$v4))
sh2 <- estimate_richness(prune_samples(smp2, ps$v2), measures = "Shannon")[smp2, 1]
sh4 <- estimate_richness(prune_samples(smp2, ps$v4), measures = "Shannon")[smp2, 1]
wt(data.frame(sample = smp2, shannon_v2 = sh2, shannon_v4 = sh4), "alpha_per_sample_both_arms.tsv")

# 5. Beta diversity agreement: Aitchison distances (clr, pseudocount half the smallest non-zero value)
ait <- function(p) {
  m <- t(otu(prune_samples(smp2, p))); m <- m[, colSums(m) > 0, drop = FALSE]
  m <- m + min(m[m > 0]) / 2; dist(t(apply(log(m), 1, function(r) r - mean(r))))
}
set.seed(81299)
mant <- mantel(ait(ps$v2), ait(ps$v4), method = "spearman", permutations = 9999)

# 6. Statistical tests: same test, both arms; flag conclusions that change at alpha = 0.05
key <- c("test", "factor", "metric")
m <- merge(st$v2, st$v4, by = key, suffixes = c("_v2", "_v4"))
pcol <- function(d, s) d[[paste0("p", s)]]
m$conclusion_changed <- (pcol(m, "_v2") < 0.05) != (pcol(m, "_v4") < 0.05)
wt(m, "stats_both_arms.tsv")

broad <- lv[lv$level == "Broadclass", ]
summ <- data.frame(metric = c(
  "samples compared", "median count ratio v4/v2 (raw)", "median gene groups v2 (raw)", "median gene groups v4 (raw)",
  "gene groups after decontam v2", "gene groups after decontam v4", "gene groups shared by name",
  "Spearman of pooled counts, shared groups", "Spearman of per-sample Shannon",
  "Mantel r, Aitchison distances", "Mantel P",
  paste0("Broadclass % v2/v4: ", broad$name), "tests compared", "tests whose conclusion changes at P = 0.05"),
  value = c(length(smp), median(tot$count_ratio_v4_v2), median(tot$groups_v2), median(tot$groups_v4),
            length(g2), length(g4), length(sh), round(cor_shared, 3),
            round(cor(sh2, sh4, method = "spearman"), 3), round(mant$statistic, 3), mant$signif,
            paste(broad$pct_v2, broad$pct_v4, sep = " / "), nrow(m), sum(m$conclusion_changed, na.rm = TRUE)))
wt(summ, "arm_comparison_summary.tsv")
print(summ)
