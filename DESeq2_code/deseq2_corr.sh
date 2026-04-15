#!/bin/bash
#SBATCH --job-name=deseq2_corr
#SBATCH --output=logs/deseq2_corr_%j.log
#SBATCH --error=logs/deseq2_corr_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00

source ~/.bashrc
conda activate rnaseq_r 

Rscript "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/code/DESeq2_code/deseq2_corr.R"

