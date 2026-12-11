# Replicates taxonomy/R/scripts/create-psobj.R and taxonomy/R/scripts/decontam.R (microbiome).
# Steps: BIOM -> phyloseq; Bacteria with an assigned phylum; tax_fix; drop taxa with mean relative
# abundance <= min_ab; decontam prevalence with the negative control (positive control labelled Sample);
# keep counts of the surviving taxa for farm samples.
# Usage: Rscript 06_taxonomy_phyloseq.R <bracken.biom> <metadata.xlsx> <samples> <neg> <pos> <kingdom>
#                <min_mean_rel_ab> <threshold> <out_raw.rds> <out_counts.rds> <out_removed.tsv>
suppressPackageStartupMessages({
  library(phyloseq); library(microViz); library(decontam); library(readxl); library(stringr)
})
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 11)
keep <- strsplit(a[3], ",")[[1]]; neg <- strsplit(a[4], ",")[[1]]; pos <- strsplit(a[5], ",")[[1]]
kingdom <- a[6]; minab <- as.numeric(a[7]); th <- as.numeric(a[8])

ps <- import_biom(a[1])
sample_names(ps) <- str_split_fixed(str_remove(sample_names(ps), ".non.host"), "_", 2)[, 1]
colnames(tax_table(ps)) <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
tax_table(ps) <- gsub("^[kpcofgs]__", "", tax_table(ps))
met <- as.data.frame(read_excel(a[2])); rownames(met) <- met$SampleID
ps <- phyloseq(otu_table(ps), tax_table(ps), sample_data(met))
ps <- prune_samples(sample_names(ps) %in% keep, ps)
message("raw: ", ntaxa(ps), " taxa x ", nsamples(ps), " samples")
saveRDS(ps, a[9])

psf <- subset_taxa(ps, Kingdom == kingdom)
psf <- subset_taxa(psf, !is.na(Phylum) & Phylum != "")
psf <- phyloseq_validate(tax_fix(psf), remove_undetected = TRUE)
pst <- transform_sample_counts(psf, function(x) x / sum(x))
psr <- filter_taxa(pst, function(x) mean(x) > minab, TRUE)
message("after kingdom and abundance filter: ", ntaxa(psr), " taxa")

sample_data(psr)$is.neg <- sample_names(psr) %in% neg
cd <- isContaminant(psr, method = "prevalence", neg = "is.neg", threshold = th)
contam <- rownames(cd)[which(cd$contaminant)]
message(length(contam), " taxa flagged by decontam prevalence")
tt <- as.data.frame(as(tax_table(psr), "matrix"))
write.table(data.frame(taxon = contam, tt[contam, c("Phylum", "Genus", "Species")]), a[11],
            sep = "\t", quote = FALSE, row.names = FALSE)

survivors <- setdiff(taxa_names(psr), contam)
out <- prune_taxa(survivors, ps)
out <- prune_samples(!sample_names(out) %in% c(neg, pos), out)
out <- prune_taxa(taxa_sums(out) > 0, out)
out <- tax_fix(out)
message("decontaminated counts: ", ntaxa(out), " taxa x ", nsamples(out), " samples")
saveRDS(out, a[10])
