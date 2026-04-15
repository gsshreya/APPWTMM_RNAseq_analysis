#!/usr/bin/env Rscript

library(tximport)
library(DESeq2)
library(readr)
library(ggplot2)
library(dplyr)
library(tibble)
library(tidyr)
library(ggrepel)
library(purrr)

# === Input Files ===
rsem_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/RSEM_Output"
metadata_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/conditions.csv"
mapping_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/mouse_ensembl_to_symbol_ens114.csv"
outdir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/Expression_Plots" 

# === Create output subdirs ===
vst_dir <- file.path(outdir, "VST")
raw_dir <- file.path(outdir, "Raw")
dir.create(vst_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(raw_dir, showWarnings = FALSE, recursive = TRUE)

# === Read files ===
sample_names <- list.dirs(rsem_dir, full.names = FALSE, recursive = FALSE)
files <- file.path(rsem_dir, sample_names, paste0(sample_names, ".genes.results"))
names(files) <- sample_names

if (!all(file.exists(files))) {
  missing <- files[!file.exists(files)]
  stop("Missing RSEM files:\n", paste(missing, collapse = "\n"))
}

metadata <- read.csv(metadata_file, row.names = 1, check.names = FALSE)
txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)

# Remove Undetermined_S0 if present
if ("Undetermined_S0" %in% colnames(txi$counts)) {
  txi$counts <- txi$counts[, colnames(txi$counts) != "Undetermined_S0"]
  txi$abundance <- txi$abundance[, colnames(txi$abundance) != "Undetermined_S0"]
  txi$length <- txi$length[, colnames(txi$length) != "Undetermined_S0"]
}

# Filter out genes with missing or zero lengths
valid_genes <- rowSums(is.na(txi$length) | txi$length == 0) == 0
txi$counts <- txi$counts[valid_genes, ]
txi$abundance <- txi$abundance[valid_genes, ]
txi$length <- txi$length[valid_genes, ]

# Subset metadata to match columns
metadata <- metadata[colnames(txi$counts), , drop = FALSE]
metadata$region <- relevel(factor(metadata$region), ref = "dH")
metadata$sex <- relevel(factor(metadata$sex), ref = "female")
metadata$genotype <- relevel(factor(metadata$genotype), ref = "WT")

# Load mapping
mapping <- read.csv(mapping_file)
mapping <- mapping[!duplicated(mapping$ENSEMBL), ]
rownames(mapping) <- mapping$ENSEMBL

# Build DESeq2 object and run VST
dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~ 1)
vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)
raw_mat <- txi$counts

# Grouping
colData(vsd)$group <- with(colData(vsd), paste(genotype, sex, region, sep = "_"))
coldata <- as.data.frame(colData(vsd)) %>% rownames_to_column("sample")

# Long format function
long_format <- function(mat) {
  as.data.frame(mat) %>%
    rownames_to_column("ENSEMBL") %>%
    pivot_longer(-ENSEMBL, names_to = "sample", values_to = "expression") %>%
    left_join(coldata, by = "sample") %>%
    mutate(SYMBOL = mapping[ENSEMBL, "SYMBOL"],
           label = ifelse(is.na(SYMBOL), ENSEMBL, paste0(ENSEMBL, " / ", SYMBOL)))
}

vst_df <- long_format(vst_mat)
raw_df <- long_format(raw_mat)

#Plotting
plot_dot <- function(df, out_dir, label_prefix) {
  genes <- unique(df$ENSEMBL)
  split_genes <- split(genes, ceiling(seq_along(genes) / 500))
  
  for (i in seq_along(split_genes)) {
    pdf(file.path(out_dir, paste0(label_prefix, "_part", i, ".pdf")), width = 8, height = 6)
    
    for (g in split_genes[[i]]) {
      sub_df <- filter(df, ENSEMBL == g)
      title <- unique(sub_df$label)
      
      p <- ggplot(sub_df, aes(x = group, y = expression)) +
        geom_jitter(width = 0.2, size = 1.5, alpha = 0.8, aes(color = group)) +
        ggrepel::geom_text_repel(aes(label = sample), size = 2.5, max.overlaps = 20) +
        theme_bw(base_size = 14) +
        theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
        labs(title = title, x = "Group (genotype_sex_region)", y = "Expression") +
        guides(color = FALSE)
      
      print(p)
    }
    
    dev.off()
  }
}

# Run for VST and Raw
plot_dot(vst_df, vst_dir, "VST")
plot_dot(raw_df, raw_dir, "Raw")
