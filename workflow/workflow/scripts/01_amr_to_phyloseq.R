# Replicates scripts/data-wrangling.R (SAB 2023-07-11) and scripts/generate-phyloseq.R (SAB 2023-11-15).
# Usage: Rscript 01_amr_to_phyloseq.R <AMR_analytic_matrix.csv> <metadata.xlsx> <samples,comma,list>
#                <out_counts.tsv> <out_geneinfo.tsv> <out_ps.rds>
suppressPackageStartupMessages({
  library(dplyr); library(stringr); library(readxl); library(phyloseq)
})
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 6)
matrix_fp <- a[1]; meta_fp <- a[2]; keep <- strsplit(a[3], ",")[[1]]
out_counts <- a[4]; out_genes <- a[5]; out_ps <- a[6]

# ---- count matrix: sum MEGARes accessions to field 5 (gene group; "|RequiresSNPConfirmation" stays attached)
b1 <- read.csv(matrix_fp, check.names = FALSE, row.names = 1)
gene <- str_split_fixed(rownames(b1), "\\|", 5)[, 5]
df1 <- cbind(b1, V5 = gene) %>% unique() %>% aggregate(. ~ V5, data = ., FUN = sum)
# NOTE (flag): unique() before aggregate() drops accessions whose count rows are identical across all
# samples within a gene group. Kept for fidelity with the original script.
rownames(df1) <- df1$V5
counts <- df1[, setdiff(colnames(df1), "V5"), drop = FALSE]
counts[is.na(counts)] <- 0
colnames(counts) <- trimws(colnames(counts), whitespace = "_.*")   # K10_S10 -> K10
counts <- counts[, intersect(keep, colnames(counts)), drop = FALSE]
missing <- setdiff(keep, colnames(counts))
if (length(missing)) message("Samples in samples.tsv but not in matrix: ", paste(missing, collapse = ","))
message("Dropped from matrix (not in samples.tsv): ",
        paste(setdiff(trimws(colnames(b1), whitespace = "_.*"), keep), collapse = ","))

# ---- gene info
genes <- as.data.frame(str_split_fixed(rownames(b1), "\\|", 5))
colnames(genes) <- c("MEG_ID", "Broadclass", "Class", "Mechanism", "Gene")
geneinfo <- genes %>% select(-MEG_ID) %>% unique()
stopifnot(!any(duplicated(geneinfo$Gene)))

write.table(counts, out_counts, sep = "\t", quote = FALSE)
write.table(genes, out_genes, sep = "\t", quote = FALSE, row.names = FALSE)

# ---- phyloseq
met <- as.data.frame(read_excel(meta_fp))
rownames(met) <- met$SampleID
tax <- as.matrix(geneinfo); rownames(tax) <- geneinfo$Gene
ps <- phyloseq(otu_table(as.matrix(counts), taxa_are_rows = TRUE), tax_table(tax), sample_data(met))
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
message("raw phyloseq: ", ntaxa(ps), " gene groups x ", nsamples(ps), " samples")
saveRDS(ps, out_ps)
