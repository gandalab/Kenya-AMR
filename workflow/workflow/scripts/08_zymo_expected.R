# NOT ORIGINAL. Builds an "expected Zymo resistome" from an AMR++ matrix of sequenced ZymoBIOMICS standards,
# as a stand-in for Stephanie's zymo-amr.rds (whose source run is unknown). Gene groups are collapsed exactly
# as in 01_amr_to_phyloseq.R (MEGARes header field 5); any group with a count > 0 in any Zymo library is kept.
# Usage: Rscript 08_zymo_expected.R <zymo AMR_analytic_matrix.csv> <out.rds>
suppressPackageStartupMessages({ library(stringr); library(phyloseq) })
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 2)
m <- read.csv(a[1], check.names = FALSE, row.names = 1)
parts <- str_split_fixed(rownames(m), "\\|", 5)
gene <- parts[, 5]
counts <- rowsum(as.matrix(m), group = gene)
keep <- rownames(counts)[rowSums(counts) > 0]
tax <- unique(data.frame(Broadclass = parts[, 2], Class = parts[, 3], Mechanism = parts[, 4],
                         Gene = gene, row.names = NULL))
tax <- tax[!duplicated(tax$Gene) & tax$Gene %in% keep, ]
rownames(tax) <- tax$Gene
ps <- phyloseq(otu_table(counts[keep, , drop = FALSE], taxa_are_rows = TRUE),
               tax_table(as.matrix(tax[keep, ])))
message(ntaxa(ps), " gene groups detected in ", nsamples(ps), " Zymo libraries; ",
        sum(tax[keep, "Broadclass"] == "Drugs"), " are drug genes")
saveRDS(ps, a[2])
