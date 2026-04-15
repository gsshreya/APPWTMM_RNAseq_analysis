#!/usr/bin/env Rscript

library(ggplot2)
library(dplyr)
library(readr)

# ============ USER INPUT ============
gsea_rds <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/GSEA/sexdiff_withingenotyperegion/sex_APP_PS1dH/fgsea_reactome_bp_sex_APP_PS1dH_results.rds"
output_pdf <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/GSEA/sexdiff_withingenotyperegion/sex_APP_PS1dH/gsea_splitbar_by_NES_sex_APP_PS1dH.pdf"

# ============ LOAD DATA ============
gsea_res <- readRDS(gsea_rds)
if (!is.data.frame(gsea_res)) gsea_res <- as.data.frame(gsea_res)
stopifnot(all(c("pathway", "NES", "padj") %in% colnames(gsea_res)))

# ============ FILTER AND SELECT TOP ============
filtered <- gsea_res %>% filter(padj < 0.1)

top_up <- filtered %>%
  filter(NES > 0) %>%
  arrange(desc(NES)) %>%
  slice_head(n = 10) %>%
  mutate(direction = "Upregulated")

top_down <- filtered %>%
  filter(NES < 0) %>%
  arrange(NES) %>%
  slice_head(n = 10) %>%
  mutate(direction = "Downregulated")

top_combined <- bind_rows(top_up, top_down) %>%
  mutate(pathway = factor(pathway, levels = c(rev(top_down$pathway), top_up$pathway)))

# ============ PLOT ============
p <- ggplot(top_combined, aes(x = NES, y = pathway, fill = direction)) +
  geom_col(width = 0.8) +
  geom_text(
    aes(label = ifelse(direction == "Upregulated", as.character(pathway), "")),
    hjust = 1.02, size = 3.2, color = "black"
  ) +
  geom_text(
    aes(label = ifelse(direction == "Downregulated", as.character(pathway), "")),
    hjust = -0.02, size = 3.2, color = "black"
  ) +
  scale_fill_manual(values = c("Upregulated" = "#d73027", "Downregulated" = "#4575b4")) +
  scale_y_discrete(labels = NULL) +  # hide default y-axis labels
  labs(
    title = "Top 10 Up- and Down-regulated Pathways Male vs Female APP/PS1 dH (adj p < 0.1)",
    x = "Normalized Enrichment Score (NES)",
    y = NULL,
    fill = "Direction"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "top",
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank()
  )

# ============ SAVE ============
ggsave(output_pdf, plot = p, width = 12, height = 6)
