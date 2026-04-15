#!/bin/bash
#SBATCH --job-name=pcagrid
#SBATCH --output=logs/pcagrid_%j.out
#SBATCH --error=logs/pcagrid_%j.err
#SBATCH --partition=cbr_q_small       
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00


source ~/.bashrc
conda activate rnaseq_r

Rscript "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/code/DESeq2_code/pcagrid.R"
