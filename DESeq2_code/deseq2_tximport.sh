#!/bin/bash
#SBATCH --job-name=deseq_txi_counts
#SBATCH --output=logs/deseq_txi_%j.log
#SBATCH --error=logs/deseq_txi_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
 
source ~/.bashrc
conda activate rnaseq_r 

Rscript "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/code/DESeq2_code/deseq2_tximport.R"

