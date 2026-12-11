# Validation against the original outputs

Tested 2026-12-07 on Erika's Mac (R 4.5.1, phyloseq 1.54.0, vegan 2.7-2, microViz 0.12.7) by running the R scripts directly on the existing project files.

## Reproduced

| Check | Original | Pipeline | Result |
|---|---|---|---|
| Gene-group count matrix (`01_amr_to_phyloseq.R`) | `data/countmatrix-cleanedall.txt`, 1,352 x 30 | 1,352 x 26 (K11, K12, K23, K30 dropped) | Identical values (max absolute difference 0) |
| Herd size, Shannon, lm | P = 0.03, Padj = 0.18 | P = 0.034, Bonferroni = 0.20 | Match (Padj rounding differs) |
| Education, Shannon, Kruskal-Wallis | P = 0.78 | P = 0.783 | Match |
| Gender, alpha | "Linear Model P = 0.43" | Model on Observed richness P = 0.36; Shannon ~ gender P = 0.77 | Original test is on Observed, not Shannon |
| PERMANOVA gender | R2 = 0.04, F(1,22) = 0.96, P = 0.58 | R2 = 0.042, F = 0.957, P = 0.54 | F and R2 identical; P within permutation error |
| PERMANOVA education | R2 = 0.12, F(3,20) = 0.93, P = 0.65 | R2 = 0.123, F = 0.934, P = 0.66 | Match |
| PERMANOVA herd size | R2 = 0.04, F(1,22) = 1.02, P = 0.32 | R2 = 0.044, F = 1.023, P = 0.32 | Match |
| Resistance type (757-gene set) | Metals 40%, multi-compound 36%, drugs 12%, biocides 11% | 40.0, 36.4, 12.2, 11.4 | Match |
| Multi-compound classes with metal | 16.5% | 16.4% (7.05 + 8.95 + 0.42) | Match |
| Metal classes | Multi-metal 45%, Cu 25%, Fe 7.5%, Hg 5.5%, Pb 1.4% | 45.7, 25.6, 7.6, 5.5, 1.4 | Match |

These numbers come from running `04_diversity_stats.R` on Stephanie's `data/decontam-ps.rds`, which is the input the draft used.

## Not yet tested locally

- `02_decontam.R` and `06_taxonomy_phyloseq.R` need the R package `decontam`, and `05_resistome_figures.R` needs `pheatmap`; neither is installed on this Mac.
- The Snakefile itself has not been dry-run because Snakemake is not installed on this Mac.
- Read-level rules (Trimmomatic, BWA, ResistomeAnalyzer, Kraken2, Bracken) need Roar Collab.

## Observations from the microbiome objects

- `taxonomy/R/ps-decontam-counts.rds` was built with older metadata: herd size has three groups (5 or less 14, 6 to 20 8, more than 20 2) and education labels differ from the resistome metadata. The pipeline rebuilds it from `bracken.biom` with the current metadata.
- Corynebacterium is the most abundant genus (mean 14%). Worth checking against published cattle faecal metagenomes, since samples came from manure piles rather than the rectum.
