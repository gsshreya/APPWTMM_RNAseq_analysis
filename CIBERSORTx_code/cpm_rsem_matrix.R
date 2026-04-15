#!/usr/bin/env Rscript

library(readr)
library(dplyr)
library(purrr)
library(stringr)
library(edgeR)

# === INPUTS ===
rsem_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/RSEM_Output"
outdir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data"
mapping_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/mouse_ensembl_to_symbol_ens114.csv"  # Columns: ENSEMBL, SYMBOL

# === Find all .genes.results files ===
gene_files <- list.files(rsem_dir, pattern = "\\.genes\\.results$", recursive = TRUE, full.names = TRUE)

# === Extract sample names from parent folder ===
sample_names <- gene_files %>%
  dirname() %>%
  basename() %>%
  make.names(unique = TRUE) %>%         # ensure valid R names
  gsub("^X", "", .)                     # remove leading "X" added by make.names

# === Read expected_counts from each file ===
count_list <- map2(gene_files, sample_names, function(file, sample) {
  df <- read_tsv(file, show_col_types = FALSE) %>%
    select(gene_id, expected_count)
  colnames(df)[2] <- sample
  return(df)
})

# === Merge all count tables on gene_id ===
count_matrix <- reduce(count_list, full_join, by = "gene_id") %>%
  arrange(gene_id)

# === Create raw count matrix ===
counts <- count_matrix[, -1]
rownames(counts) <- count_matrix$gene_id

# === Create DGEList and normalize ===
dge <- DGEList(counts = counts)
dge <- calcNormFactors(dge)

# === Compute CPM (non-log, normalized) ===
cpm_matrix <- cpm(dge, log = FALSE, normalized.lib.sizes = TRUE)

# Clean sample names (column names): remove "X" prefix from auto-fixed names
colnames(cpm_matrix) <- gsub("^X", "", colnames(cpm_matrix))

# === Add gene_id back temporarily for merging ===
cpm_matrix <- data.frame(gene_id = rownames(cpm_matrix), cpm_matrix)

# === Load mapping file: ENSEMBL to SYMBOL ===
mapping_df <- read_csv(mapping_file, show_col_types = FALSE) %>%
  distinct(ENSEMBL, SYMBOL) %>%
  filter(!is.na(SYMBOL) & SYMBOL != "")

# === Merge and filter to keep only SYMBOL ===
final_df <- cpm_matrix %>%
  left_join(mapping_df, by = c("gene_id" = "ENSEMBL")) %>%
  filter(!is.na(SYMBOL)) %>%
  select(-gene_id) %>%
  relocate(SYMBOL)

# === Remove duplicate gene symbols by keeping row with highest total CPM ===
final_df <- final_df %>%
  group_by(SYMBOL) %>%
  slice_max(rowSums(across(where(is.numeric))), n = 1) %>%
  ungroup()

# === Write to TSV and CSV (with SYMBOL as first column) ===
tsv_file <- file.path(outdir, "cibersortx_input_CPM_matrix.tsv")
csv_file <- file.path(outdir, "cibersortx_input_CPM_matrix.csv")

write_tsv(final_df, tsv_file)
write_csv(final_df, csv_file)

cat("CPM matrix with gene symbols written to:\n", tsv_file, "\n", csv_file, "\n")
