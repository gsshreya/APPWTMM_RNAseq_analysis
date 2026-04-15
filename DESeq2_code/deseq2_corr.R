#!/usr/bin/env Rscript

library(readr)
library(dplyr)
library(ggplot2)
library(tibble)

# === INPUT FILES ===
male_file   <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/sexspecific/genotype_male/deseq2_rsem_tximport_genotype_male_results.csv"
female_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/sexspecific/genotype_female/deseq2_rsem_tximport_genotype_female_results.csv"
output_dir  <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/sexspecific"
output_pdf  <- file.path(output_dir, "correlation_female_vs_male_noisefilt.pdf")

# === READ DATA ===
male <- read_csv(male_file, show_col_types = FALSE)
female <- read_csv(female_file, show_col_types = FALSE)

# Move rownames to gene column
male <- column_to_rownames(male, var = colnames(male)[1]) %>% rownames_to_column(var = "gene")
female <- column_to_rownames(female, var = colnames(female)[1]) %>% rownames_to_column(var = "gene")

# Rename columns
male <- male %>% rename(pval_male = pvalue, padj_male = padj, log2fc_male = log2FoldChange)
female <- female %>% rename(pval_female = pvalue, padj_female = padj, log2fc_female = log2FoldChange)

# === MERGE AND CATEGORIZE ===
merged <- full_join(male, female, by = "gene") %>%
  mutate(category = case_when(
    !is.na(padj_female) & padj_female < 0.05 & abs(log2fc_female) > 1 &
      (is.na(padj_male) | padj_male >= 0.05 | abs(log2fc_male) <= 1) ~ "Only Female",
    
    !is.na(padj_male) & padj_male < 0.05 & abs(log2fc_male) > 1 &
      (is.na(padj_female) | padj_female >= 0.05 | abs(log2fc_female) <= 1) ~ "Only Male",
    
    !is.na(padj_female) & padj_female < 0.05 & abs(log2fc_female) > 1 &
      !is.na(padj_male) & padj_male < 0.05 & abs(log2fc_male) > 1 ~ "Significant in Both",
    
    TRUE ~ "Significant in Neither"
  )) %>%
  filter(!is.na(log2fc_female) & !is.na(log2fc_male))  # keep only complete log2FC

# === Custom Colors ===
custom_colors <- c(
  "Significant in Both" = "purple",
  "Only Female" = "red",
  "Only Male" = "blue",
  "Significant in Neither" = "black"
)

# === PDF OUTPUT ===
pdf(output_pdf, width = 7, height = 6)

# === PVAL CORRELATION PLOT ===
merged <- merged %>%
  mutate(
    log10_pval_female = -log10(pval_female),
    log10_pval_male = -log10(pval_male)
  )

filtered_merged <- merged %>% filter(log10_pval_female <= 90, log10_pval_male <= 90)
pval_cor <- cor(filtered_merged$log10_pval_female, filtered_merged$log10_pval_male, use = "complete.obs")
xpos <- min(filtered_merged$log10_pval_female, na.rm = TRUE)
ypos <- max(filtered_merged$log10_pval_male, na.rm = TRUE)

# Count per category post-filter
pval_counts <- table(filtered_merged$category)
pval_labels <- paste0(names(pval_counts), " (n = ", pval_counts, ")")
names(pval_labels) <- names(pval_counts)

ggplot(filtered_merged, aes(x = log10_pval_female, y = log10_pval_male)) +
  geom_point(aes(color = category), size = 1.5, alpha = 0.6) +
  scale_color_manual(values = custom_colors, labels = pval_labels) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  annotate("text", x = xpos, y = ypos, label = paste0("Pearson r = ", round(pval_cor, 3)),
           hjust = 0, vjust = 1.2, size = 5) +
  labs(
    title = "Raw p-value Correlation: Female vs Male (Genotype)",
    x = "-log10 Raw p-value (Female)",
    y = "-log10 Raw p-value (Male)",
    color = "Significance"
  ) +
  theme_minimal(base_size = 13)

message("Excluded genes with -log10(pval) > 90; Remaining genes: ", nrow(filtered_merged))

# === LOG2FC CORRELATION (padj < 0.1 in either) ===
merged_filtered <- merged %>%
  filter((!is.na(padj_female) & padj_female < 0.1) |
         (!is.na(padj_male) & padj_male < 0.1))

fc_cor <- cor(merged_filtered$log2fc_female, merged_filtered$log2fc_male, use = "complete.obs")
x_fc <- min(merged_filtered$log2fc_female, na.rm = TRUE)
y_fc <- max(merged_filtered$log2fc_male, na.rm = TRUE)

# Count per category post-filter
fc_counts <- table(merged_filtered$category)
fc_labels <- paste0(names(fc_counts), " (n = ", fc_counts, ")")
names(fc_labels) <- names(fc_counts)

ggplot(merged_filtered, aes(x = log2fc_female, y = log2fc_male)) +
  geom_point(aes(color = category), size = 1.5, alpha = 0.6) +
  scale_color_manual(values = custom_colors, labels = fc_labels) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  annotate("text", x = x_fc, y = y_fc, label = paste0("Pearson r = ", round(fc_cor, 3)),
           hjust = 0, vjust = 1.2, size = 5) +
  labs(
    title = "Log2FC Correlation (Filtered by padj only): Female vs Male (Genotype)",
    x = "log2FC (Female)",
    y = "log2FC (Male)",
    color = "Significance"
  ) +
  theme_minimal(base_size = 13)

message("Filtered for padj < 0.1 only; Remaining genes: ", nrow(merged_filtered))

dev.off()
