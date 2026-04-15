#!/bin/bash
#SBATCH --job-name=deseq2_analysis
#SBATCH --output=logs/deseq2_%j.out
#SBATCH --error=logs/deseq2_%j.err
#SBATCH --partition=cbr_q_small          # Change as needed
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00


source ~/.bashrc
conda activate rnaseq_r

Rscript "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/code/DESeq2_code/deseq2_1.R"

