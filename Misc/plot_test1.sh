#!/bin/bash
#SBATCH --job-name=plot_pair
#SBATCH --output=logs/plot_pair_%j.out
#SBATCH --error=logs/plot_pair_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --time=01:00:00
#SBATCH --mem=8G

# Load conda env (ensure it has tximport + dependencies)
source ~/.bashrc
conda activate rnaseq_r

# Run the script
Rscript "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/code/Misc/plot_test1.R"

