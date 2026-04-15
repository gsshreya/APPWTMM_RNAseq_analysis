#!/usr/bin/env Rscript

library(tximport)
library(DESeq2)
library(readr)
library(ggplot2)

# === Input/Output Paths ===
rsem_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/RSEM_Output/"
metadata_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/conditions.csv"
output_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/genodiff_withinsexregion/genodiff_maledH"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# === RSEM Files ===
sample_names <- list.dirs(rsem_dir, full.names = FALSE, recursive = FALSE)
files <- file.path(rsem_dir, sample_names, paste0(sample_names, ".genes.results"))
names(files) <- sample_names

missing <- files[!file.exists(files)]
if (length(missing) > 0) {
    cat("Missing RSEM files:\n")
    print(missing)
} else {
    cat("All RSEM files found.\n")
}

cat("Samples from RSEM files:\n")
print(names(files))

# === Metadata ===
metadata <- read.csv(metadata_file, row.names = 1, check.names = FALSE)
cat("Metadata loaded. Sample names:\n")
print(rownames(metadata))
cat("Metadata sample count:", nrow(metadata), "\n")

# === tximport ===
txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
cat("tximport completed.\n")
cat("Samples in txi:\n")
print(colnames(txi$counts))
cat("Initial gene count matrix dimensions:", paste(dim(txi$counts), collapse = " x "), "\n")

# Remove "Undetermined_S0"
if ("Undetermined_S0" %in% colnames(txi$counts)) {
    cat("Removing sample Undetermined_S0.\n")
    txi$counts    <- txi$counts[, colnames(txi$counts) != "Undetermined_S0"]
    txi$abundance <- txi$abundance[, colnames(txi$abundance) != "Undetermined_S0"]
    txi$length    <- txi$length[, colnames(txi$length) != "Undetermined_S0"]
}

# Filter invalid genes
valid_genes <- rowSums(is.na(txi$length) | txi$length == 0) == 0
cat("Genes before filtering:", nrow(txi$length), "\n")
txi$counts    <- txi$counts[valid_genes, ]
txi$abundance <- txi$abundance[valid_genes, ]
txi$length    <- txi$length[valid_genes, ]
cat("Invalid genes filtered. Remaining genes:", nrow(txi$length), "\n")

# Match metadata to txi
matched_samples <- intersect(colnames(txi$counts), rownames(metadata))
cat("Matching metadata to txi samples...\n")
metadata <- metadata[matched_samples, , drop = FALSE]
txi$counts    <- txi$counts[, matched_samples]
txi$abundance <- txi$abundance[, matched_samples]
txi$length    <- txi$length[, matched_samples]

cat("Matched sample names used for downstream analysis:\n")
print(rownames(metadata))

# Convert to factors
metadata$region   <- as.factor(metadata$region)
metadata$sex      <- as.factor(metadata$sex)
metadata$genotype <- as.factor(metadata$genotype)
metadata$region   <- relevel(metadata$region, ref = "dH")
metadata$sex   <- relevel(metadata$sex, ref = "female")
metadata$genotype <- relevel(metadata$genotype, ref = "WT")
cat("Factors assigned and reference levels set.\n")

# Filter for female samples
cat("Filtering for samples...\n")
metadata <- metadata[metadata$sex == "male", , drop = FALSE]
metadata <- metadata[metadata$region == "dH", , drop = FALSE]
txi$counts    <- txi$counts[, rownames(metadata)]
txi$abundance <- txi$abundance[, rownames(metadata)]
txi$length    <- txi$length[, rownames(metadata)]
cat("Male dH samples retained:\n")
print(rownames(metadata))

# === DESeq2 ===
cat("Creating DESeq2 object...\n")
dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~ genotype )
cat("DESeqDataSet created using design: ~ genotype")
cat("Final sample names in DESeq2 object:\n")
print(colnames(dds))
cat("Final sample count:", ncol(dds), "\n")
cat("Final gene count:", nrow(dds), "\n")

# === DESeq2 Run ===
dds <- DESeq(dds)
res <- results(dds)
summary(res)

cat("DESeq run completed.\n")

# === Results ===
res_df <- as.data.frame(res)
res_df <- res_df[!is.na(res_df$padj) & !is.na(res_df$log2FoldChange), ]
cat("Results extracted. Genes with valid statistics:", nrow(res_df), "\n")

write.csv(res_df,
          file = file.path(output_dir, "deseq2_rsem_tximport_genotype_maledH_results.csv"),
          row.names = TRUE)

# Filter significant genes
padj_thresh <- 0.05
logfc_thresh <- 1
sig_res_df <- res_df[res_df$padj < padj_thresh & abs(res_df$log2FoldChange) > logfc_thresh, ]
cat("Number of significant genes (padj < 0.05 & abs(log2FC) > 1):", nrow(sig_res_df), "\n")

write.csv(sig_res_df,
          file = file.path(output_dir, "deseq2_rsem_tximport_genotype_maledH_signifgenes.csv"),
          row.names = TRUE)

# === Plots ===
# Volcano
volcano_file <- file.path(output_dir, "volcano_rsem_tximport_genotype_maledH_plot.pdf")
sig_count <- nrow(sig_res_df)

pdf(volcano_file)
ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(alpha = 0.6, color = "black") +
    geom_point(data = subset(res_df, padj < padj_thresh & abs(log2FoldChange) > logfc_thresh),
               color = "red") +
    annotate("text", x = Inf, y = Inf, label = paste0("Significant genes: ", sig_count),
             hjust = 1.1, vjust = 1.5, size = 4, fontface = "bold") +
    theme_minimal() +
    labs(
        title = "Volcano Plot Genotype Only (Male dH)",
        x = "Log2 Fold Change",
        y = "-Log10 Adjusted p-value"
    )
dev.off()
cat("Volcano plot saved to:", volcano_file, "\n")

# MA Plot
ma_file <- file.path(output_dir, "MA_rsem_tximport_genotype_maledH_plot.pdf")
pdf(ma_file)
plotMA(res, ylim = c(-5, 5), main = "MA Plot Genotype Only (Male dH)", alpha = padj_thresh)
mtext(paste("Significant genes:", sig_count), side = 3, adj = 1, line = 0.5, font = 2)
dev.off()
cat("MA plot saved to:", ma_file, "\n")

