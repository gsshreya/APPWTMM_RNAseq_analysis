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
deseq2_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/RSEM_TXIMPORT/genotype_bothaccounted/deseq2_rsem_tximport_genoacc_results.csv"
mapping_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/mouse_ensembl_to_symbol_ens114.csv"
outdir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/GSEA/waldstat/genotype_covariatescontrolled"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# === Step 1: Read DESeq2 Results ===
cat("Reading DESeq2 data...\n")
res <- read_csv(deseq2_file, show_col_types = FALSE)
res <- column_to_rownames(res, var = colnames(res)[1])
res$gene <- gsub("\\.\\d+$", "", rownames(res))  # remove .1, .2 from Ensembl IDs

# === Step 2: Read Mapping ===
cat("Reading Ensembl ? Symbol mapping...\n")
mapping <- read_csv(mapping_file, show_col_types = FALSE) %>%
  filter(!is.na(SYMBOL), SYMBOL != "") %>%
  distinct(ENSEMBL, .keep_all = TRUE)

# === Step 3: Merge with DESeq2 and rank ===
res$ENSEMBL <- res$gene
res_annot <- as_tibble(res) %>%
  left_join(mapping, by = "ENSEMBL") %>%
  rename(symbol = SYMBOL) %>%
  filter(!is.na(symbol), !is.na(stat))

cat("Genes ready for ranking:", nrow(res_annot), "\n")

ranks <- res_annot %>%
  group_by(symbol) %>%
  slice_max(abs(stat), n = 1) %>%
  ungroup() %>%
  arrange(desc(stat)) %>%
  select(symbol, stat) %>%
  deframe()

cat("Total ranked genes:", length(ranks), "\n")

# === Step 4: Load GO:BP, KEGG, and Reactome Gene Sets ===
cat("Loading gene sets: GO:BP, KEGG, Reactome...\n")
go_bp <- msigdbr(species = "Mus musculus", db_species = "MM", collection = "M5", subcollection = "GO:BP")
reactome <- msigdbr(species = "Mus musculus", db_species = "MM", collection = "M2", subcollection = "CP:REACTOME")

combined_sets <- bind_rows(go_bp, reactome)
pathways_list <- combined_sets %>%
  select(gs_name, gene_symbol) %>%
  split(x = .$gene_symbol, f = .$gs_name)

cat("Total pathways loaded:", length(pathways_list), "\n")

# === Step 5: Run GSEA (fgseaMultilevel) ===
cat("Running fgseaMultilevel...\n")
gsea_res <- fgseaMultilevel(
  pathways = pathways_list,
  stats = ranks,
  minSize = 15,
  maxSize = 500
) %>%
  arrange(padj)

# === Step 6: Save Results ===
write_csv(gsea_res, file.path(outdir, "fgsea_reactome_bp_genotype_covariatescontrolled_results.csv"))
saveRDS(gsea_res, file.path(outdir, "fgsea_reactome_bp_genotype_covariatescontrolled_results.rds"))
cat("GSEA results saved.\n")

# === Step 7: Plot Top Pathways ===
top_pathways <- gsea_res %>% head(10)

pdf(file.path(outdir, "fgsea_reactome_bp_genotype_covariatescontrolled_top_pathways.pdf"), width = 8, height = 6)
plotGseaTable(pathways_list[top_pathways$pathway], ranks, gsea_res, gseaParam = 1)
dev.off()

cat("? Done. Outputs written to:", outdir, "\n")
