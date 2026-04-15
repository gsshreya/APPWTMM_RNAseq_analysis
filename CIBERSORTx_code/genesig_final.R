#!/usr/bin/env Rscript

# === LOAD LIBRARIES ===
suppressPackageStartupMessages({
  library(hdf5r)
  library(data.table)       # using fread instead of readr::read_csv
  library(dplyr)
  library(edgeR)
  library(tibble)
  library(DelayedArray)
  library(future.apply)
})

# === INPUTS ===
h5_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data/allen_gene_matrix.h5"
metadata_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data/metadata.csv"
outdir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data/"
dir.create(outdir, showWarnings = FALSE)

# === LOAD METADATA & FILTER TO HIP ===
metadata <- fread(metadata_file, encoding = "UTF-8", data.table = FALSE)

# Fix any BOM-related characters in column names
colnames(metadata)[1] <- gsub("^ï\\.\\.", "", colnames(metadata)[1])

# Proceed with filtering
metadata <- metadata %>%
  rename(cell = sample_name) %>%
  filter(region_label == "HIP")

# === OPEN HDF5 & READ ONLY NECESSARY BARCODES ===
h5 <- H5File$new(h5_file, mode = "r")
genes <- h5[["data/gene"]]$read()
barcodes <- h5[["data/samples"]]$read()
counts_ds <- h5[["data/counts"]]

# Match HIP barcodes to indices
hip_barcodes <- intersect(metadata$cell, barcodes)
barcode_idx <- match(hip_barcodes, barcodes)

# Preallocate counts matrix (genes × HIP barcodes)
counts_hip <- matrix(0L, nrow = dim(counts_ds)[2], ncol = length(barcode_idx))
for (i in seq_along(barcode_idx)) {
  counts_hip[, i] <- counts_ds[ barcode_idx[i], ]
}
h5$close_all()

rownames(counts_hip) <- genes
colnames(counts_hip) <- hip_barcodes

# === TMM NORMALIZATION (DelayedArray for memory efficiency) ===
dge <- DGEList(counts = DelayedArray(counts_hip))
dge <- calcNormFactors(dge)
cpm_mat <- cpm(dge, log = FALSE, normalized.lib.sizes = TRUE)

# === WRITE SINGLE-CELL CPM MATRIX ===
sc_expr_file <- file.path(outdir, "sc_expression_matrix.csv")
write_csv(as.data.frame(as.matrix(cpm_mat)) %>%
            rownames_to_column("Gene"), sc_expr_file)

# === WRITE ANNOTATION FILE ===
annotations <- metadata %>%
  filter(cell %in% hip_barcodes) %>%
  distinct(cell, cluster_label) %>%
  rename(Cell = cell, CellType = cluster_label)

annotation_file <- file.path(outdir, "sc_annotations.csv")
write_csv(annotations, annotation_file)

# === PARALLELIZED TRIMMED MEAN PER CLUSTER ===
plan(multisession, workers = 4)
cluster_list <- split(annotations$Cell, annotations$CellType)

trimmed_means_mat <- future_sapply(cluster_list, function(cells) {
  apply(cpm_mat[, cells, drop = FALSE], 1, function(x) mean(x, trim = 0.1))
})

# === WRITE CLUSTER-LEVEL SIGNATURE MATRIX ===
signature_df <- as.data.frame(trimmed_means_mat) %>%
  rownames_to_column("Gene")

write_csv(signature_df, file.path(outdir, "cluster_signature_matrix_trimmed_mean.csv"))
write_tsv(signature_df, file.path(outdir, "cluster_signature_matrix_trimmed_mean.tsv"))

cat("✅ Outputs written to:", outdir, "\n",
    "- Single-cell CPM matrix:", sc_expr_file, "\n",
    "- Cell annotations:", annotation_file, "\n",
    "- HIP-only trimmed mean cluster signature matrix\n")
