#!/usr/bin/env Rscript

library(readr)
library(dplyr)

# === INPUT FILES ===
cpm_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data/trimmed_means_cpm_matrix.csv"
metadata_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data/metadata.csv"
outdir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data"

# === OUTPUT FILES ===
tsv_file <- file.path(outdir, "cibersortx_signature_matrix_HIP.tsv")
csv_file <- file.path(outdir, "cibersortx_signature_matrix_HIP.csv")

# === Load CPM matrix ===
cpm_df <- read_csv(cpm_file)
gene_col <- "feature"
gene_names <- cpm_df[[gene_col]]
expr_mat <- as.data.frame(cpm_df[ , -1])
rownames(expr_mat) <- gene_names

# === Load metadata ===
metadata <- read_csv(metadata_file)

# === Identify cluster_labels that occur in HIP region ===
hip_clusters <- metadata %>%
  filter(region_label == "HIP") %>%
  pull(cluster_label) %>%
  unique()

# === Filter CPM matrix to only HIP clusters ===
hip_expr_mat <- expr_mat[ , colnames(expr_mat) %in% hip_clusters, drop = FALSE]

# === Recombine with gene names and export ===
signature_df <- tibble::tibble(!!gene_col := rownames(hip_expr_mat), hip_expr_mat)

write_tsv(signature_df, tsv_file)
write_csv(signature_df, csv_file)

cat("? Signature matrix filtered to HIP clusters written to:\n",
    "- TSV:", tsv_file, "\n",
    "- CSV:", csv_file, "\n")
