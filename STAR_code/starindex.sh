#!/bin/bash
#SBATCH --job-name=star_index
#SBATCH --output=logs/star_index_%j.log
#SBATCH --error=logs/star_index_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=16G
#SBATCH --time=6:00:00

source ~/.bashrc
conda activate star_env

REF="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/Mus_musculus.GRCm39.dna.primary_assembly.fa"
GTF="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/Mus_musculus.GRCm39.114.filtered.gtf"
OUT_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/STAR_proteincoding_index"
mkdir -p $OUT_DIR

# Run STAR genomeGenerate with 1 thread
STAR \
--runThreadN 6 \
--runMode genomeGenerate \
--genomeDir $OUT_DIR \
--genomeFastaFiles $REF \
--sjdbGTFfile $GTF \
--sjdbOverhang 50
