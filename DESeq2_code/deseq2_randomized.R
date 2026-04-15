#!/usr/bin/env Rscript

library(tximport)
library(DESeq2)
library(readr)
library(ggplot2)
library(dplyr)

# === Input paths ===
rsem_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/RSEM_Output"
metadata_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/conditions.csv"
output_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/RSEM_TXIMPORT/randomized"

# === Set thresholds ===
padj_thresh <- 0.05
logfc_thresh <- 1

# === Detect sample files ===
sample_names <- list.dirs(rsem_dir, full.names = FALSE, recursive = FALSE)
files <- file.path(rsem_dir, sample_names, paste0(sample_names, ".genes.results"))
names(files) <- sample_names

if (!all(file.exists(files))) {
  missing <- files[!file.exists(files)]
  stop("Missing RSEM files:\n", paste(missing, collapse = "\n"))
}

# === Load metadata ===
metadata <- read.csv(metadata_file, row.names = 1, check.names = FALSE)

# === Load original DESeq2 results ===
original_res_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/RSEM_TXIMPORT/region_bothaccounted/deseq2_rsem_tximport_regionacc_results.csv"
original_res_df <- read.csv(original_res_file, row.names = 1)
original_res_df <- original_res_df[!is.na(original_res_df$log2FoldChange), , drop = FALSE]
original_res_df$gene <- rownames(original_res_df)

# === Run DESeq2 after randomizing each condition ===
for (i in 1:6) {
  set.seed(100 + i)

  run_outdir <- file.path(output_dir, paste0("random_", i))
  dir.create(run_outdir, recursive = TRUE, showWarnings = FALSE)

  # Randomize metadata
  md_original <- metadata
  md_random <- metadata
  md_random$sex <- sample(md_random$sex)
  md_random$genotype <- sample(md_random$genotype)
  md_random$region <- sample(md_random$region)

  cat("=== Randomization Iteration:", i, "===\n")
  cat("Genotype shuffle:\n")
  cat(paste(rownames(md_original), ":", as.character(md_original$genotype), "->", as.character(md_random$genotype)), sep = "\n")
  cat("\nSex shuffle:\n")
  cat(paste(rownames(md_original), ":", as.character(md_original$sex), "->", as.character(md_random$sex)), sep = "\n")
  cat("\nRegion shuffle:\n")
  cat(paste(rownames(md_original), ":", as.character(md_original$region), "->", as.character(md_random$region)), sep = "\n")
  cat("===================================\n\n")

  # Set reference levels
  md_random$sex <- as.factor(md_random$sex)
  md_random$genotype <- as.factor(md_random$genotype)
  md_random$region <- as.factor(md_random$region)
  
  md_random$genotype <- relevel(md_random$genotype, ref = "WT")
  md_random$sex      <- relevel(md_random$sex, ref = "female")
  md_random$region   <- relevel(md_random$region, ref = "dH")

  # === tximport ===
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

  md_random <- md_random[colnames(txi$counts), , drop = FALSE]

  # === DESeq2 ===
  dds <- DESeqDataSetFromTximport(txi, colData = md_random, design = ~sex + genotype + region)
  dds <- DESeq(dds)
  res <- results(dds)

  res_df <- as.data.frame(res)
  res_df <- res_df[!is.na(res_df$padj) & !is.na(res_df$log2FoldChange), ]

  # Save results
  write.csv(res_df, file = file.path(run_outdir, paste0("random_deseq2_", i, ".csv")), row.names = TRUE)

  sig_res_df <- res_df %>% filter(padj < padj_thresh & abs(log2FoldChange) > logfc_thresh)
  write.csv(sig_res_df, file = file.path(run_outdir, paste0("random_deseq2_", i, "_siggenes.csv")), row.names = TRUE)

  sig_count <- nrow(sig_res_df)

  # Volcano Plot
  pdf(file.path(run_outdir, paste0("random_deseq2_", i, "_volcano.pdf")))
  ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(alpha = 0.5, color = "black") +
    geom_point(data = sig_res_df, color = "red") +
    annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5,
             label = paste0("Significant genes: ", sig_count),
             size = 4, fontface = "bold") +
    theme_minimal() +
    labs(title = paste("Volcano Plot (Random Run", i, ")"),
         x = "Log2 Fold Change", y = "-Log10 Adjusted p-value")
  dev.off()

  # MA Plot
  pdf(file.path(run_outdir, paste0("random_deseq2_", i, "_MA.pdf")))
  plotMA(res, ylim = c(-5, 5),
         main = paste("MA Plot (Random Run", i, ")"),
         alpha = padj_thresh)
  mtext(paste("Significant genes:", sig_count), side = 3, adj = 1, line = 0.5, font = 2)
  dev.off()

  # Correlation with original
  merged_res <- inner_join(
    original_res_df %>% select(gene, log2FoldChange, pvalue),
    res_df %>% mutate(gene = rownames(.)) %>% select(gene, log2FoldChange, pvalue),
    by = "gene",
    suffix = c("_orig", "_rand")
  )

  cor_log2fc <- cor(merged_res$log2FoldChange_orig, merged_res$log2FoldChange_rand, use = "complete.obs")
  cor_logpval <- cor(-log10(merged_res$pvalue_orig), -log10(merged_res$pvalue_rand), use = "complete.obs")

  pdf(file.path(run_outdir, paste0("correlation_log2fc_pval_run", i, ".pdf")), width = 10, height = 5)
  par(mfrow = c(1, 2))

  plot(merged_res$log2FoldChange_orig, merged_res$log2FoldChange_rand,
       xlab = "log2FC (Original)", ylab = "log2FC (Randomized)",
       main = "Log2FC Correlation", pch = 20, col = rgb(0, 0, 1, 0.5))
  abline(0, 1, col = "red")
  legend("topleft", legend = paste0("r = ", round(cor_log2fc, 3)), bty = "n")

  plot(-log10(merged_res$pvalue_orig), -log10(merged_res$pvalue_rand),
       xlab = "-log10(pval) (Original)", ylab = "-log10(pval) (Randomized)",
       main = "-log10(pval) Correlation", pch = 20, col = rgb(1, 0, 0, 0.5))
  abline(0, 1, col = "blue")
  legend("topleft", legend = paste0("r = ", round(cor_logpval, 3)), bty = "n")

  dev.off()
}
