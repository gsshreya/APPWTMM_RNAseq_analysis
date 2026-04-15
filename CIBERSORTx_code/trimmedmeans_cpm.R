#!/usr/bin/env Rscript

library(readr)
library(dplyr)

input_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data/trimmed_means.csv"  # Replace with actual file

outdir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data"

output_file <- file.path(outdir, "trimmed_means_cpm_matrix.csv")

log2_cpm_df <- read_csv(input_file)

gene_names <- log2_cpm_df$feature
log2_cpm_matrix <- as.matrix(log2_cpm_df[ , -1])
rownames(log2_cpm_matrix) <- gene_names

cpm_matrix <- 2^log2_cpm_matrix - 1

cpm_df <- as.data.frame(cpm_matrix)
cpm_df <- tibble::tibble(feature = rownames(cpm_matrix), cpm_df)

write_csv(cpm_df, output_file)

cat("CPM matrix saved to:\n", output_file, "\n")

