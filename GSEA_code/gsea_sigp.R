#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
})

# === File paths ===
deseq2_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/RSEM_TXIMPORT/region_bothaccounted/deseq2_rsem_tximport_regionacc_results.csv"
mapping_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/GSEA/mouse_ensembl_to_symbol_full.csv"
outdir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/GSEA/signedpvalue"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# === Step 1: Read DESeq2 Results ===
cat("Reading DESeq2 data...\n")
res <- read_csv(deseq2_file, show_col_types = FALSE)
res <- column_to_rownames(res, var = colnames(res)[1])  # assumes 1st column is gene ID
res$gene <- gsub("\\.\\d+$", "", rownames(res))  # remove version suffix

# === Step 2: Read Mapping ===
cat("Reading Ensembl ? Symbol mapping...\n")
mapping <- read_csv(mapping_file, show_col_types = FALSE) %>%
  filter(!is.na(SYMBOL), SYMBOL != "") %>%
  distinct(ENSEMBL, .keep_all = TRUE)

# === Step 3: Join Mapping to DESeq2 Results ===
res$ENSEMBL <- res$gene
res_annot <- res %>%
  as_tibble() %>%
  left_join(mapping, by = "ENSEMBL") %>%
  rename(symbol = SYMBOL) %>%
  filter(!is.na(symbol), !is.na(stat))

cat("Genes ready for ranking:", nrow(res_annot), "\n")

# === Step 4: Rank Genes by signed raw p value ===
ranks <- res_annot %>%
  filter(!is.na(pvalue) & !is.na(log2FoldChange) & pvalue > 0) %>%
  mutate(signed_p = -log10(pvalue) * sign(log2FoldChange)) %>%
  group_by(symbol) %>%
  slice_max(abs(signed_p), n = 1) %>%
  ungroup() %>%
  arrange(desc(signed_p)) %>%
  select(symbol, signed_p) %>%
  deframe()

cat("Total ranked genes:", length(ranks), "\n")

# === Step 5: Load Gene Sets ===
cat("Loading sets...\n")
reactome_mouse <- msigdbr(species = "Mus musculus", collection = "M2", db_species="MM") %>%
  select(gs_name, gene_symbol) %>%
  split(x = .$gene_symbol, f = .$gs_name)

# === Step 6: Run GSEA ===
cat("Running FGSEA...\n")
gsea_res <- fgseaMultilevel(
  pathways = reactome_mouse,
  stats = ranks,
  minSize = 15,
  maxSize = 500
) %>%
  arrange(padj)

# === Step 7: Save Results ===
write_csv(gsea_res, file.path(outdir, "fgsea__M2_results_full.csv"))
cat("GSEA results saved.\n")
saveRDS(gsea_res, file.path(outdir, "fgsea_M2_results_full.rds"))


# === Step 8: Plot Top 10 Pathways ===
top_pathways <- gsea_res %>% head(10)

pdf(file.path(outdir, "fgsea_M2_pval_top_pathways_full.pdf"), width = 8, height = 6)
plotGseaTable(reactome_mouse[top_pathways$pathway], ranks, gsea_res, gseaParam = 1)
dev.off()

cat("Done. Output written to:", outdir, "\n")
