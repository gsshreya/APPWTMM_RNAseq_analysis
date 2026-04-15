#!/usr/bin/env Rscript

library(tximport)
library(DESeq2)
library(readr)
library(ggplot2)
library(dplyr)

# === Input paths ===
rsem_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/RSEM_Output"
metadata_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/conditions.csv"
original_res_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/RSEM_TXIMPORT/region_bothaccounted/deseq2_rsem_tximport_regionacc_results.csv"
output_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/RSEM_TXIMPORT/region_pc_corrected"

padj_thresh <- 0.05
logfc_thresh <- 1

# === Sample paths ===
sample_names <- list.dirs(rsem_dir, full.names = FALSE, recursive = FALSE)
files <- file.path(rsem_dir, sample_names, paste0(sample_names, ".genes.results"))
names(files) <- sample_names

if (!all(file.exists(files))) {
  stop("Missing RSEM files:\n", paste(files[!file.exists(files)], collapse = "\n"))
}

# === Metadata ===
metadata <- read.csv(metadata_file, row.names = 1, check.names = FALSE)

# === tximport ===
txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
valid_genes <- rowSums(is.na(txi$length) | txi$length == 0) == 0
txi$counts <- txi$counts[valid_genes, ]
txi$abundance <- txi$abundance[valid_genes, ]
txi$length <- txi$length[valid_genes, ]

metadata <- metadata[colnames(txi$counts), , drop = FALSE]

# === Set reference levels ===
metadata$region <- relevel(factor(metadata$region), ref = "dH")
metadata$sex <- relevel(factor(metadata$sex), ref = "female")
metadata$genotype <- relevel(factor(metadata$genotype), ref = "WT")

# === Create DESeq2 object for VST ===
dds_vst <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~1)
vst <- vst(dds_vst, blind = TRUE)
vst_mat <- assay(vst)

# === Compute PCA from VST ===
pca <- prcomp(t(vst_mat))
metadata$PC1 <- pca$x[rownames(metadata), 1]
metadata$PC2 <- pca$x[rownames(metadata), 2]
metadata$PC3 <- pca$x[rownames(metadata), 3]
metadata$PC4 <- pca$x[rownames(metadata), 4]

# === Final DESeq2 object with PC-corrected model ===
dds <- DESeqDataSetFromTximport(txi, colData = metadata,
                                design = ~ PC2 + PC3 + PC4 + sex + genotype + region)
dds <- DESeq(dds)
res <- results(dds, contrast = c("region", "dH", "vH"))

res_df <- as.data.frame(res)
res_df <- res_df[!is.na(res_df$padj) & !is.na(res_df$log2FoldChange), ]
sig_res_df <- res_df %>% filter(padj < padj_thresh & abs(log2FoldChange) > logfc_thresh)
sig_count <- nrow(sig_res_df)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(res_df, file.path(output_dir, "deseq2_pc_l3_corrected_results.csv"))
write.csv(sig_res_df, file.path(output_dir, "deseq2_pc_l3_corrected_signigenes.csv"))

# === Volcano plot ===
pdf(file.path(output_dir, "volcano_pc_l3_corrected_plot.pdf"))
ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(alpha = 0.5, color = "black") +
  geom_point(data = sig_res_df, color = "red") +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5,
           label = paste0("Significant genes: ", sig_count),
           size = 4, fontface = "bold") +
  theme_minimal() +
  labs(title = "Volcano Plot: Region (PC-corrected)",
       x = "Log2 Fold Change", y = "-Log10 Adjusted p-value")
dev.off()

# === MA plot ===
pdf(file.path(output_dir, "MA_pc_l3_corrected_plot.pdf"))
plotMA(res, ylim = c(-5, 5),
       main = "MA Plot: Region (PC-corrected)", alpha = padj_thresh)
mtext(paste("Significant genes:", sig_count), side = 3, adj = 1, line = 0.5, font = 2)
dev.off()

# === Correlation with original ===
original_res <- read.csv(original_res_file, row.names = 1)
original_res$gene <- rownames(original_res)
res_df$gene <- rownames(res_df)

merged_res <- inner_join(
  original_res %>% select(gene, log2FoldChange, pvalue),
  res_df %>% select(gene, log2FoldChange, pvalue),
  by = "gene",
  suffix = c("_orig", "_pc")
)

cor_log2fc <- cor(merged_res$log2FoldChange_orig, merged_res$log2FoldChange_pc, use = "complete.obs")
cor_logpval <- cor(-log10(merged_res$pvalue_orig), -log10(merged_res$pvalue_pc), use = "complete.obs")

pdf(file.path(output_dir, "correlation_pc_l3_vs_original.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))

plot(merged_res$log2FoldChange_orig, merged_res$log2FoldChange_pc,
     xlab = "log2FC (Original)", ylab = "log2FC (PC-corrected)",
     main = "Log2FC Correlation", pch = 20, col = rgb(0, 0, 1, 0.5))
abline(0, 1, col = "red")
legend("topleft", legend = paste0("r = ", round(cor_log2fc, 3)), bty = "n")

plot(-log10(merged_res$pvalue_orig), -log10(merged_res$pvalue_pc),
     xlab = "-log10(pval) (Original)", ylab = "-log10(pval) (PC-corrected)",
     main = "-log10(pval) Correlation", pch = 20, col = rgb(1, 0, 0, 0.5))
abline(0, 1, col = "blue")
legend("topleft", legend = paste0("r = ", round(cor_logpval, 3)), bty = "n")

dev.off()

