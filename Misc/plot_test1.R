library(ggplot2)
library(dplyr)

# === Define base paths ===
base_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis"
fc_dir <- file.path(base_dir, "fc_gene_counts_csv", "STAR_sortmerna_protein_proper")
star_dir <- file.path(base_dir, "star_gene_counts_csv", "STAR_sortmerna_protein_proper")
plot_dir <- file.path(base_dir, "pairplots", "fc_vs_quant")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# === Loop through all 25 samples ===
for (i in 1:25) {
  # Use Undetermined_S0 for the last sample
  sample_name <- if (i == 25) "Undetermined_S0" else paste0(i, "_S", i)

  fc_file <- file.path(fc_dir, paste0(sample_name, "_counts.csv"))
  star_file <- file.path(star_dir, paste0(sample_name, "_counts.csv"))
  output_plot <- file.path(plot_dir, paste0(sample_name, "_fc_vs_starquant.png"))

  if (!file.exists(fc_file) || !file.exists(star_file)) {
    message("Skipping ", sample_name, " (missing file)")
    next
  }

  # Load data
  fc <- read.csv(fc_file, stringsAsFactors = FALSE)
  star <- read.csv(star_file, stringsAsFactors = FALSE)

  # Rename columns
  colnames(fc) <- c("GeneID", "FC_Counts")
  colnames(star) <- c("GeneID", "Star_Quant_Counts")

  # Convert counts to numeric
  fc$FC_Counts <- as.numeric(fc$FC_Counts)
  star$Star_Quant_Counts <- as.numeric(star$Star_Quant_Counts)

  # Merge and fill NAs
  merged <- merge(fc, star, by = "GeneID", all = TRUE)
  merged[is.na(merged)] <- 0

  # Log-transform with pseudocount
  merged <- merged %>%
    mutate(log_FC = log10(FC_Counts + 1),
           log_Star = log10(Star_Quant_Counts + 1))

  # Plot
  p <- ggplot(merged, aes(x = FC_Counts + 1, y = Star_Quant_Counts + 1)) +
    geom_point(alpha = 0.5, color = "steelblue", size = 1.2) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray30") +
    scale_x_log10() +
    scale_y_log10() +
    labs(title = paste0("FeatureCounts vs STAR Quant: ", sample_name),
         x = "FeatureCounts (log10)", y = "STAR Quant (log10)") +
    theme_bw(base_size = 14)

  # Save
  ggsave(output_plot, plot = p, width = 7, height = 6, dpi = 300)
  message("? Saved: ", output_plot)
}
