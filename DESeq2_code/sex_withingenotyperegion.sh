#!/bin/bash
#SBATCH --job-name=sex_wgr
#SBATCH --output=logs/sex_wgr_%j.out
#SBATCH --error=logs/sex_wgr_%j.err
#SBATCH --partition=cbr_q_small       
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00


source ~/.bashrc
conda activate rnaseq_r

Rscript "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/code/DESeq2_code/sex_withingenotyperegion.R"

