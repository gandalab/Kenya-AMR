# What is in the negative and positive controls (SNP-confirmed resistome counts and Bracken species),
# and what decontam would flag from the negative control. Descriptive only; nothing is removed.
# Usage: controls_report.R <matrix.csv> <samples.tsv> <neg> <pos> <threshold> <neg.bracken> <pos.bracken> <out_dir>
suppressPackageStartupMessages({library(phyloseq); library(decontam)})
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 8)
neg <- a[3]; pos <- a[4]; th <- as.numeric(a[5]); out <- a[8]
samples <- read.delim(a[2])
farms <- samples$sample[samples$role == "farm"]

# Counts per gene group (MEGARes header: accession|type|class|mechanism|group)
m <- read.csv(a[1], row.names = 1, check.names = FALSE)
colnames(m) <- sub("_.*", "", colnames(m))
stopifnot(all(samples$sample %in% colnames(m)))
h <- do.call(rbind, lapply(strsplit(rownames(m), "|", fixed = TRUE), `[`, 2:5))
key <- paste(h[, 1], h[, 2], h[, 3], h[, 4], sep = "|")
g <- rowsum(as.matrix(m[, samples$sample]), key)
g <- g[rowSums(g) > 0, , drop = FALSE]
info <- as.data.frame(do.call(rbind, strsplit(rownames(g), "|", fixed = TRUE)))
names(info) <- c("type", "class", "mechanism", "group")
write.table(cbind(info, g), file.path(out, "resistome_group_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

farm_counts <- rowSums(g[, farms]); farm_n <- rowSums(g[, farms] > 0)

# decontam, prevalence method, negative control only (positive control left out)
ps <- phyloseq(otu_table(g[, c(farms, neg)], taxa_are_rows = TRUE),
               sample_data(data.frame(is.neg = c(farms, neg) == neg, row.names = c(farms, neg))))
cd <- isContaminant(ps, method = "prevalence", neg = "is.neg", threshold = th)
flagged <- rownames(g) %in% rownames(cd)[which(cd$contaminant)]

pct <- function(x, total) if (total > 0) sprintf("%.1f%%", 100 * x / total) else "NA"
table_md <- function(d) c(paste0("| ", paste(names(d), collapse = " | "), " |"),
                          paste0("|", strrep("---|", ncol(d))),
                          apply(d, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")))

section <- function(s, title, file, bracken) {
  v <- g[, s]; o <- order(-v); o <- o[v[o] > 0]
  d <- data.frame(info[o, ], counts = v[o], farms_with_it = farm_n[o], farm_counts = farm_counts[o],
                  decontam_would_flag = flagged[o])
  write.table(d, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE)
  by_type <- tapply(v, info$type, sum)
  b <- read.delim(bracken, quote = ""); b <- b[order(-b$new_est_reads), ]
  top <- head(d, 15)
  c(paste0("## ", title), "",
    sprintf("- Resistome: %s counts in %d gene groups. Farm libraries: %s to %s counts, median %s.",
            format(round(sum(v)), big.mark = ","), length(o),
            format(round(min(colSums(g[, farms]))), big.mark = ","),
            format(round(max(colSums(g[, farms]))), big.mark = ","),
            format(round(median(colSums(g[, farms]))), big.mark = ",")),
    paste0("- By type: ", paste(names(by_type), format(round(by_type), big.mark = ",", trim = TRUE), collapse = ", "), "."),
    sprintf("- Also found in farms: %d of %d gene groups, carrying %s of all farm counts.",
            sum(farm_n[o] > 0), length(o), pct(sum(farm_counts[o]), sum(farm_counts))), "",
    "Top gene groups:", "",
    if (nrow(top)) table_md(data.frame(group = top$group, class = top$class, counts = round(top$counts),
                        share = sapply(top$counts, pct, sum(v)), farms_with_it = top$farms_with_it)) else "none", "",
    "Top species (Bracken):", "",
    table_md(data.frame(species = head(b$name, 15), reads = head(b$new_est_reads, 15),
                        share = sapply(head(b$new_est_reads, 15), pct, sum(b$new_est_reads)))), "",
    paste0("Full gene list: `", file, "`"), "")
}

writeLines(c(
  "# What is in the controls", "",
  "AMR++ v4 SNP-confirmed counts summed to MEGARes gene groups, and Bracken species. Nothing has been removed.", "",
  section(neg, paste0(neg, ", negative control"), "negative_control_gene_groups.tsv", a[6]),
  section(pos, paste0(pos, ", ZymoBIOMICS positive control"), "positive_control_gene_groups.tsv", a[7]),
  "## What decontam would flag", "",
  sprintf("- Prevalence method, threshold %s, with %s as the only negative control.", th, neg),
  sprintf("- It would flag %d of %d gene groups, carrying %s of farm counts and found in a median of %s of %d farms.",
          sum(flagged), nrow(g), pct(sum(farm_counts[flagged]), sum(farm_counts)),
          if (any(flagged)) median(farm_n[flagged]) else "0", length(farms))),
  file.path(out, "controls_report.md"))
