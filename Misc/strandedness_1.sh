#!/bin/bash
#SBATCH --job-name=infer_strand
#SBATCH --output=logs/infer_experiment_%j.out
#SBATCH --error=logs/infer_experiment_%j.err
#SBATCH --partition=cbr_q_small          # or your relevant partition
#SBATCH --time=00:10:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G

# === Load modules / activate conda ===
source ~/.bashrc
conda activate rseqc_env   # Make sure RSeQC is installed in this env

# === Define inputs ===
BED_FILE="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/GRCm39_GENCODE_VM36.nochr.bed"
BAM_FILE="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_PolyGtrimmed/1_S1/Aligned.sortedByCoord.out.bam"

# === Run infer_experiment.py ===
infer_experiment.py -r "$BED_FILE" -i "$BAM_FILE"

