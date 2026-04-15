library(ggplot2)
library(dplyr)

# === Define base paths ===
base_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis"
fc_dir <- file.path(base_dir, "fc_gene_counts_csv", "STAR_sortmerna_protein_proper")
kallisto_dir <- file.path(base_dir, "split_kallisto_counts", "sortmerna_protein")
plot_dir <- file.path(base_dir, "pairplots", "fc_vs_kallisto")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# === Sample names: 1_S1 to 24_S24 + Undetermined_S0 ===
samples <- c(paste0(1:24, "_S", 1:24), "Undetermined_S0")

# === Loop through all samples ===
for (sample_name in samples) {
  fc_file <- file.path(fc_dir, paste0(sample_name, "_counts.csv"))
  kallisto_file <- file.path(kallisto_dir, paste0(sample_name, "_counts.csv"))
  output_plot <- file.path(plot_dir, paste0(sample_name, "_fc_vs_kallisto.png"))

  if (!file.exists(fc_file) || !file.exists(kallisto_file)) {
    message("Skipping ", sample_name, " (missing file)")
    next
  }

  # Load data
  fc <- read.csv(fc_file, stringsAsFactors = FALSE)
  kallisto <- read.csv(kallisto_file, stringsAsFactors = FALSE)

  # Rename columns
  colnames(fc) <- c("GeneID", "FC_Counts")
  colnames(kallisto) <- c("GeneID", "Kallisto_Counts")

  # Convert to numeric
  fc$FC_Counts <- as.numeric(fc$FC_Counts)
  kallisto$Kallisto_Counts <- as.numeric(kallisto$Kallisto_Counts)

  # Merge and fill NAs
  merged <- merge(fc, kallisto, by = "GeneID", all = TRUE)
  merged[is.na(merged)] <- 0

  # Log-transform with pseudocount
  merged <- merged %>%
    mutate(log_FC = log10(FC_Counts + 1),
           log_Kallisto = log10(Kallisto_Counts + 1))

  # Plot
  p <- ggplot(merged, aes(x = FC_Counts + 1, y = Kallisto_Counts + 1)) +
    geom_point(alpha = 0.5, color = "steelblue", size = 1.2) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray30") +
    scale_x_log10() +
    scale_y_log10() +
    labs(title = paste0("FeatureCounts vs Kallisto: ", sample_name),
         x = "FeatureCounts (log10)", y = "Kallisto (log10)") +
    theme_bw(base_size = 14)

  # Save plot
  ggsave(output_plot, plot = p, width = 7, height = 6, dpi = 300)
  message("Saved: ", output_plot)
}
