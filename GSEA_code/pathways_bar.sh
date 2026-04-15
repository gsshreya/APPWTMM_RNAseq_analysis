#!/bin/bash
#SBATCH --job-name=pathways_bar
#SBATCH --output=logs/pathways_bar_%j.log
#SBATCH --error=logs/pathways_bar_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00

source ~/.bashrc
conda activate rnaseq_r 

Rscript "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/code/GSEA_code/pathways_bar.R"




