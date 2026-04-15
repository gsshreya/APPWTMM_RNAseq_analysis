#!/usr/bin/env Rscript

library(tximport)
library(DESeq2)
library(readr)
library(ggplot2)

rsem_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/RSEM_Output"
metadata_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/conditions.csv"
output_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/RSEM_TXIMPORT/genotype"

sample_names <- list.dirs(rsem_dir, full.names = FALSE, recursive = FALSE)
files <- file.path(rsem_dir, sample_names, paste0(sample_names, ".genes.results"))
names(files) <- sample_names


if (!all(file.exists(files))) {
  missing <- files[!file.exists(files)]
  stop("Missing RSEM files:\n", paste(missing, collapse = "\n"))
}


metadata <- read.csv(metadata_file, row.names = 1, check.names = FALSE)


txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)


if ("Undetermined_S0" %in% colnames(txi$counts)) {
  txi$counts <- txi$counts[, colnames(txi$counts) != "Undetermined_S0"]
  txi$abundance <- txi$abundance[, colnames(txi$abundance) != "Undetermined_S0"]
  txi$length <- txi$length[, colnames(txi$length) != "Undetermined_S0"]
}


valid_genes <- rowSums(is.na(txi$length) | txi$length == 0) == 0
txi$counts <- txi$counts[valid_genes, ]
txi$abundance <- txi$abundance[valid_genes, ]
txi$length <- txi$length[valid_genes, ]


metadata <- metadata[colnames(txi$counts), , drop = FALSE]


metadata$region <- as.factor(metadata$region)
metadata$sex <- as.factor(metadata$sex)
metadata$genotype <- as.factor(metadata$genotype)

metadata$genotype <- relevel(metadata$genotype, ref = "WT")
metadata$sex      <- relevel(metadata$sex, ref = "female")
metadata$region   <- relevel(metadata$region, ref = "dH")

# === Create DESeq2 object ===
dds <- DESeqDataSetFromTximport(txi,
                                colData = metadata,
                                design = ~ genotype * region * sex)  # design

# Run DESeq2 
dds <- DESeq(dds)
res <- results(dds)

# === Filter out rows with NA in key columns ===
res_df <- as.data.frame(res)
res_df <- res_df[!is.na(res_df$padj) & !is.na(res_df$log2FoldChange), ]

# 
write.csv(res_df,
          file = file.path(output_dir, "deseq2_rsem_tximportgenotype_results.csv"),
          row.names = TRUE)
          

# significance threshold
padj_thresh <- 0.05
logfc_thresh <- 1

# Subset significant genes
sig_res_df <- res_df[res_df$padj < padj_thresh & abs(res_df$log2FoldChange) > logfc_thresh, ]

write.csv(sig_res_df,
          file = file.path(output_dir, "deseq2_rsem_tximport_genotype_signigenes.csv"),
          row.names = TRUE)


volcano_file <- file.path(output_dir, "volcano_rsem_tximport_genotype_plot.pdf")


sig_count <- sum(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1, na.rm = TRUE)

pdf(volcano_file)
ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(alpha = 0.6, color = "black") +
  geom_point(data = subset(res_df, padj < 0.05 & abs(log2FoldChange) > 1), color = "red") +
  annotate("text", x = Inf, y = Inf, label = paste0("Significant genes: ", sig_count),
           hjust = 1.1, vjust = 1.5, size = 4, fontface = "bold") +
  theme_minimal() +
  labs(
    title = "Volcano Plot Genotype Only (RSEM)",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted p-value"
  )
dev.off()


# === MA Plot ===
ma_file <- file.path(output_dir, "MA_rsem_tximport_genotype_plot.pdf")

pdf(ma_file)
plotMA(res, ylim = c(-5, 5), main = "MA Plot Genotype Only (RSEM)", alpha=0.05)
mtext(paste("Significant genes:", sig_count), side = 3, adj = 1, line = 0.5, font = 2)
dev.off()

