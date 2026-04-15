#!/bin/bash
#SBATCH --job-name=rsem_index_mouse
#SBATCH --output=logs/rsem_index_mouse_%j.out
#SBATCH --error=logs/rsem_index_mouse_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00

# === Load RSEM module ===
module load rsem

# === Set paths for Mouse GRCm39 ===
FASTA="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/Mus_musculus.GRCm39.dna.primary_assembly.fa"
GTF="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/Mus_musculus.GRCm39.114.filtered.gtf"
OUT_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/RSEM_Index"

# RSEM prefix name
RSEM_PREFIX="GRCm39_RSEM"


# === Build the RSEM index ===
rsem-prepare-reference \
  --gtf "$GTF" \
  --num-threads 8 \
  "$FASTA" \
  "$OUT_DIR/$RSEM_PREFIX"

echo "✅ RSEM index built successfully at: $OUT_DIR/$RSEM_PREFIX.*"

