#!/bin/bash
#SBATCH --job-name=multiqc
#SBATCH --output=logs/multiqc_%j.out
#SBATCH --error=logs/multiqc_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00

# Activate conda environment
source ~/.bashrc
conda activate multiqc_env

# Navigate to FastQC output directory
#cd /gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/fastq/sortmerna_output/fastqc
cd /gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/FastQC_MultiQC/PolyGTrimmed_fastqc
# Run MultiQC
multiqc . -o /gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/FastQC_MultiQC/PolyGTrimmed_multiqc

