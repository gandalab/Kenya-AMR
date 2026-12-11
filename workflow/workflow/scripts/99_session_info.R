# Write R and package versions used by the analysis rules.
suppressPackageStartupMessages({
  pk <- c("phyloseq", "microViz", "vegan", "decontam", "pheatmap", "ggplot2", "dplyr", "tidyr",
          "readxl", "biomformat", "yaml", "patchwork", "viridis")
  for (p in pk) library(p, character.only = TRUE)
})
out <- commandArgs(trailingOnly = TRUE)[1]
sink(out); print(sessionInfo()); sink()
