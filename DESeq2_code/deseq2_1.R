#!/usr/bin/env Rscript

library(DESeq2)
library(ggplot2)


# === Create output directory ===
outdir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/FeatureCounts"


# === Load data ===
# Load and inspect your CSV
raw_counts <- read.csv("/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/counts_matrix.csv", row.names = 1, check.names = FALSE)

# Convert to a numeric matrix safely
counts <- as.matrix(raw_counts)

# Confirm it is numeric
if (!is.numeric(counts)) {
  stop("Counts matrix contains non-numeric values.")
}

# Check for negative values
if (any(counts < 0, na.rm = TRUE)) {
  stop("Counts matrix contains negative values.")
}


metadata <- read.csv("/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/conditions.csv", row.names = 1, check.names=FALSE)

print("COUNTS sample names:")
print(colnames(counts))

print("METADATA sample names:")
print(rownames(metadata))

print("In counts but not metadata:")
print(setdiff(colnames(counts), rownames(metadata)))

print("In metadata but not counts:")
print(setdiff(rownames(metadata), colnames(counts)))

# Match metadata order to counts
metadata <- metadata[colnames(counts), , drop=FALSE]


# Check that sample names match
if (!all(colnames(counts) %in% rownames(metadata))) {
  stop("Sample names in counts and metadata do not match.")
}

# Match metadata order to counts
metadata <- metadata[colnames(counts), , drop=FALSE]

# === Create DESeq2 dataset ===
dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = metadata,
                              design = ~ region)

# === Filter out low-count genes ===
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

# === Run DESeq2 ===
dds <- DESeq(dds)
res <- results(dds)

# === Save results ===
write.csv(as.data.frame(res), file = file.path(outdir, "deseq2_featurecounts_multimap_results.csv"))

# === MA Plot ===
pdf(file.path(outdir, "MA_featurecounts_plot.pdf"))
plotMA(res, ylim = c(-5, 5))
dev.off()

# === Volcano Plot === 
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df$significant <- with(res_df, padj < 0.05 & abs(log2FoldChange) > 1)

pdf(file.path(outdir, "volcano_featurecounts_plot.pdf"))
ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = significant)) +
  geom_point(alpha = 0.6) +
  scale_color_manual(values = c("black", "red")) +
  theme_minimal() +
  labs(title = "Volcano Plot", x = "Log2 Fold Change", y = "-Log10 Adjusted p-value")
dev.off()

