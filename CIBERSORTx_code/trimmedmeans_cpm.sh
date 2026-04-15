#!/bin/bash
#SBATCH --job-name=trimmedmeans_cpm
#SBATCH --output=logs/trimmedmeans_cpm_%j.log
#SBATCH --error=logs/trimmedmeans_cpm_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00

source ~/.bashrc
conda activate rnaseq_r

Rscript "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/code/CIBERSORTx_code/trimmedmeans_cpm.R"


