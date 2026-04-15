#!/usr/bin/env Rscript

library(tximport)
library(DESeq2)
library(readr)
library(dplyr)
library(ggplot2)
library(tidyr)
library(purrr)
library(ggrepel)
library(patchwork)
library(inflection)

metadata_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/conditions.csv"
rsem_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/RSEM_Output"
outdir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/PCA"
dir.create(outdir, showWarnings = FALSE)


samples <- read_csv(metadata_file, show_col_types = FALSE)
stopifnot("sample" %in% colnames(samples))

files <- file.path(rsem_dir, samples$sample, paste0(samples$sample, ".genes.results"))
names(files) <- samples$sample


txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)

nonzero_length <- rowSums(txi$length > 0, na.rm = TRUE) == ncol(txi$length)
txi$abundance <- txi$abundance[nonzero_length, ]
txi$counts    <- txi$counts[nonzero_length, ]
txi$length    <- txi$length[nonzero_length, ]


dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~1)
dds <- dds[rowSums(counts(dds)) > 1, ]
vst_counts <- vst(dds, blind = TRUE)

# PCA
pca <- prcomp(t(assay(vst_counts)), scale. = TRUE)
percent_var <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)

pca_df <- as.data.frame(pca$x[, 1:4]) %>%
  mutate(sample = rownames(.)) %>%
  left_join(samples, by = "sample")

# PCA Plot
plot_pc <- function(x, y) {
  xlab <- paste0(x, " (", percent_var[as.integer(substr(x, 3, 3))], "%)")
  ylab <- paste0(y, " (", percent_var[as.integer(substr(y, 3, 3))], "%)")

  ggplot(pca_df, aes_string(x = x, y = y, color = "region", shape = "genotype", fill = "sex")) +
    geom_point(size = 3, stroke = 0.5) +
    scale_shape_manual(values = c("APP_PS1" = 21, "WT" = 22)) +
    scale_fill_manual(values = c("male" = "white", "female" = "black")) +
    geom_text_repel(aes(label = sample), size = 2.5) +
    labs(x = xlab, y = ylab) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.title = element_blank(),
      legend.text = element_text(size = 9)
    ) +
    guides(
      fill = guide_legend(
        override.aes = list(shape = 21, fill = c("black", "white")),
        order = 3
      ),
      shape = guide_legend(order = 2),
      color = guide_legend(order = 1)
    )
}


# Grid
pc_combos <- combn(paste0("PC", 1:4), 2, simplify = FALSE)
plots <- map(pc_combos, ~plot_pc(.x[1], .x[2]))

combined_plot <- wrap_plots(plots, ncol = 2) + 
  plot_layout(guides = "collect") & 
  theme(legend.position = "bottom")

ggsave(file.path(outdir, "pca_grid_scaled.png"), plot = combined_plot, width = 10, height = 12)

# Scree plot
pc_var <- data.frame(
  PC = factor(paste0("PC", 1:length(percent_var)), levels = paste0("PC", 1:length(percent_var))),
  PC_num = 1:length(percent_var),
  Variance = percent_var
)

scree_plot <- ggplot(pc_var, aes(x = PC_num, y = Variance)) +
  geom_line(color = "steelblue", size = 1) +
  geom_point(color = "steelblue", size = 2) +
  scale_x_continuous(breaks = pc_var$PC_num, labels = pc_var$PC) +
  labs(
    title = "Scree Plot",
    x = "Principal Component",
    y = "Variance Explained (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  )

ggsave(file.path(outdir, "scree_plot_scaled.png"), plot = scree_plot, width = 20, height = 4, dpi = 300)
