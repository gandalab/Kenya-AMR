# Alpha and beta diversity tests for gender, education and herd size.
# Replicates scripts/gender.R, education.R, herdsize-3.R (resistome) and taxonomy/R/scripts/alpha-div.R,
# beta-div.R (microbiome). Every test the manuscript reports is labelled "original"; checks added for the
# review are labelled "check" or "sensitivity" and are not in the original work.
# Usage: Rscript 04_diversity_stats.R <decontam_ps.rds> <config.yaml> <out_dir> <resistome|taxonomy>
suppressPackageStartupMessages({
  library(phyloseq); library(microViz); library(vegan); library(yaml)
})
a <- commandArgs(trailingOnly = TRUE)
ps <- readRDS(a[1]); cfg <- yaml::read_yaml(a[2]); out_dir <- a[3]; dataset <- a[4]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
st <- cfg$stats; f <- st$factors
sd <- data.frame(sample_data(ps))
sd[[f$education]] <- factor(sd[[f$education]], levels = st$education_order)
sample_data(ps) <- sample_data(sd)

res <- list()
add <- function(test, factor, metric, stat, df, p, origin, note = "") {
  res[[length(res) + 1]] <<- data.frame(dataset, test, factor, metric, statistic = stat, df = df,
                                        p = p, origin, note)
}

# ---------------- alpha diversity (unrarefied counts, as original)
set.seed(st$seed_alpha)
alpha <- estimate_richness(ps, measures = c("Shannon", "Observed"))
alpha$depth <- sample_sums(ps)
alpha <- cbind(alpha, sd[rownames(alpha), unlist(f)])
write.table(cbind(sample = rownames(alpha), alpha), file.path(out_dir, "alpha_per_sample.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sh <- shapiro.test(alpha$Shannon)
add("Shapiro-Wilk", "all", "Shannon", round(sh$statistic, 4), NA, sh$p.value, "original",
    "education.R used this to justify Kruskal-Wallis; same data used with lm for gender and herd size")

fit_p <- function(m) { s <- summary(m)$fstatistic; pf(s[1], s[2], s[3], lower.tail = FALSE) }
G <- alpha[[f$gender]]; E <- alpha[[f$education]]; H <- alpha[[f$herd_size]]

if (dataset == "resistome") {
  m <- lm(Observed ~ G + H + G:H, data = alpha)
  add("lm (model p)", "gender x herd size", "Observed", round(summary(m)$fstatistic[1], 3),
      paste(summary(m)$fstatistic[2:3], collapse = ","), fit_p(m), "original",
      "gender.R fits Observed richness (Shannon.Observed), not Shannon; manuscript reports this P as Shannon")
}
m <- lm(Shannon ~ G, data = alpha)
add("lm", "gender", "Shannon", round(summary(m)$fstatistic[1], 3),
    paste(summary(m)$fstatistic[2:3], collapse = ","), fit_p(m),
    ifelse(dataset == "resistome", "check", "original"), "Shannon ~ gender, the test the text describes")
k <- kruskal.test(Shannon ~ E, data = alpha)
add("Kruskal-Wallis", "education", "Shannon", round(k$statistic, 3), k$parameter, k$p.value, "original")
m <- lm(Shannon ~ H, data = alpha)
add("lm", "herd size", "Shannon", round(summary(m)$fstatistic[1], 3),
    paste(summary(m)$fstatistic[2:3], collapse = ","), fit_p(m), "original")
for (nm in c("gender", "herd_size")) {
  if (length(unique(alpha[[f[[nm]]]])) != 2) { message("skip Wilcoxon for ", nm, ": not 2 levels"); next }
  w <- suppressWarnings(wilcox.test(alpha$Shannon ~ alpha[[f[[nm]]]]))
  add("Wilcoxon rank-sum", nm, "Shannon", w$statistic, NA, w$p.value, "check",
      "nonparametric test consistent with the Shapiro-Wilk result")
}
add("Spearman", "depth", "Shannon", round(cor(alpha$Shannon, alpha$depth, method = "spearman"), 3), NA,
    cor.test(alpha$Shannon, alpha$depth, method = "spearman", exact = FALSE)$p.value, "check",
    "does Shannon track counts per sample?")

if (isTRUE(st$sensitivity$depth_adjusted_alpha)) {
  for (nm in names(f)) {
    m <- lm(as.formula(paste("Shannon ~", f[[nm]], "+ log10(depth)")), data = alpha)
    an <- anova(m)
    add("lm + log10(depth)", nm, "Shannon", round(an[1, "F value"], 3), paste(an[1, "Df"], an[3, "Df"], sep = ","),
        an[1, "Pr(>F)"], "sensitivity")
  }
}
if (isTRUE(st$sensitivity$rarefied_alpha)) {
  depth <- min(sample_sums(ps))
  rar <- replicate(100, {
    r <- rarefy_even_depth(ps, sample.size = depth, rngseed = FALSE, replace = FALSE, verbose = FALSE)
    estimate_richness(r, measures = "Shannon")[sample_names(ps), "Shannon"]
  })
  alpha$Shannon_rarefied <- rowMeans(rar)
  for (nm in names(f)) {
    k <- kruskal.test(alpha$Shannon_rarefied ~ alpha[[f[[nm]]]])
    add("Kruskal-Wallis, rarefied", nm, "Shannon", round(k$statistic, 3), k$parameter, k$p.value, "sensitivity",
        paste0("rarefied to ", depth, " counts, mean of 100 draws"))
  }
  write.table(cbind(sample = rownames(alpha), alpha), file.path(out_dir, "alpha_per_sample.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---------------- beta diversity: Aitchison via microViz, as original
ait <- ps %>% tax_transform("compositional", keep_counts = FALSE) %>% dist_calc("aitchison")
for (nm in names(f)) {
  b <- bdisp_get(dist_bdisp(ait, variables = f[[nm]]))[[1]]$anova
  add("betadisper ANOVA", nm, "Aitchison", round(b$`F value`[1], 3), paste(b$Df, collapse = ","),
      b$`Pr(>F)`[1], "original")
  p <- perm_get(dist_permanova(ait, seed = st$seed_permanova, variables = f[[nm]], n_perms = st$n_perms))
  add("PERMANOVA (adonis2)", nm, "Aitchison", round(p$F[1], 3), paste(p$Df[1], p$Df[2], sep = ","),
      p$`Pr(>F)`[1], "original", paste0("R2 = ", round(p$R2[1], 3)))
}

out <- do.call(rbind, res)
orig <- out$origin == "original" & out$test != "Shapiro-Wilk" & !grepl("betadisper|Observed", paste(out$test, out$metric))
out$p_bonferroni <- NA
out$p_bonferroni[orig] <- pmin(1, out$p[orig] * st$bonferroni_n)
out$p_BH_within_origin <- ave(out$p, out$origin, FUN = function(x) p.adjust(x, "BH"))
write.table(out, file.path(out_dir, "stats_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---------------- composition percentages (mean of per-sample relative abundance, as Fig 3 to 5)
rel <- transform_sample_counts(ps, function(x) x / sum(x))
mean_rel <- rowMeans(as(otu_table(rel), "matrix"))
tt <- as.data.frame(as(tax_table(ps), "matrix"))
comp <- list()
pct <- function(rank, subset_col = NULL, subset_val = NULL) {
  keep <- if (is.null(subset_col)) rep(TRUE, nrow(tt)) else tt[[subset_col]] == subset_val
  v <- tapply(mean_rel[keep], tt[keep, rank], sum)
  data.frame(level = rank, within = ifelse(is.null(subset_val), "all", subset_val),
             name = names(v), pct = round(100 * v / sum(v), 2))
}
if (dataset == "resistome") {
  comp <- rbind(pct("Broadclass"), pct("Class", "Broadclass", "Multi-compound"),
                pct("Class", "Broadclass", "Metals"), pct("Class", "Broadclass", "Drugs"))
} else {
  comp <- rbind(pct("Phylum"), pct("Genus"))
  comp <- comp[order(comp$level, -comp$pct), ]
}
write.table(comp, file.path(out_dir, "composition_percentages.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("done: ", nrow(out), " tests")
