library(dplyr)
library(data.table)

# === File paths ===
fc_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/counts/fc_gene_counts_csv/STAR_sortmerna_protein_proper/1_S1_counts.csv"
kallisto_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/counts/split_kallisto_counts_csv/sortmerna_protein/1_S1_counts.csv"
gtf_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/Mus_musculus.GRCm39.114.gtf"
output_file <- "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/outlier_genes_with_coords.csv"

# === Load gene counts ===
fc <- read.csv(fc_file, stringsAsFactors = FALSE)
kallisto <- read.csv(kallisto_file, stringsAsFactors = FALSE)
colnames(fc) <- c("GeneID", "FC_Counts")
colnames(kallisto) <- c("GeneID", "Kallisto_Counts")

# Convert to numeric
fc$FC_Counts <- as.numeric(fc$FC_Counts)
kallisto$Kallisto_Counts <- as.numeric(kallisto$Kallisto_Counts)

# === Merge count data ===
merged <- merge(fc, kallisto, by = "GeneID", all = TRUE)
merged[is.na(merged)] <- 0

# === Define outliers based on log scale ===
merged <- merged %>%
  mutate(log_FC = log10(FC_Counts + 1),
         log_Kallisto = log10(Kallisto_Counts + 1))

# Define horizontal outliers: very low kallisto
horizontal <- merged %>% filter(log_Kallisto < 0.5 & log_FC > 1)

# Define vertical outliers: very low featureCounts
vertical <- merged %>% filter(log_FC < 0.5 & log_Kallisto > 1)

# Combine outliers
outliers <- bind_rows(horizontal, vertical)

# === Parse GTF file to get gene-level annotations ===
gtf <- fread(gtf_file, sep = "\t", header = FALSE, data.table = FALSE)
gtf <- gtf[gtf$V3 == "gene", ]  # only gene entries

# Extract fields
extract_attr <- function(attr, key) {
  sub(paste0(".*", key, " \"([^\"]+)\".*"), "\\1", attr)
}

gtf_parsed <- gtf %>%
  transmute(
    Chromosome = V1,
    Start = V4,
    End = V5,
    Strand = V7,
    Attribute = V9,
    GeneID = extract_attr(V9, "gene_id"),
    GeneName = extract_attr(V9, "gene_name"),
    Biotype = extract_attr(V9, "gene_biotype")
  ) %>%
  distinct(GeneID, .keep_all = TRUE)

# === Merge annotations ===
outliers_annotated <- merge(outliers, gtf_parsed, by = "GeneID", all.x = TRUE)

# === Save output ===
write.csv(outliers_annotated, output_file, row.names = FALSE)
