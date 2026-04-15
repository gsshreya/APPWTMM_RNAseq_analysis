library(dplyr)


input_dir <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/counts/fc_gene_counts_csv/STAR_sortmerna_protein_multimap/"
output_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/DESeq2/counts_multimap_matrix.csv"
file_list <- list.files(input_dir, pattern = "_counts\\.csv$", full.names = TRUE)


counts_list <- lapply(file_list, function(file) {
  df <- read.csv(file, stringsAsFactors = FALSE)
  colname <- gsub("_counts\\.csv$", "", basename(file))  
  colnames(df) <- c("GeneID", colname)
  return(df)
})


counts_matrix <- Reduce(function(x, y) full_join(x, y, by = "GeneID"), counts_list)
counts_matrix[is.na(counts_matrix)] <- 0


write.csv(counts_matrix, file = output_file, row.names = FALSE)

