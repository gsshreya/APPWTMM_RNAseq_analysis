#!/bin/bash
#SBATCH --job-name=cadapt_PE
#SBATCH --output=logs/trim_%j.log
#SBATCH --partition=cbr_q_small
#SBATCH --nodes=1
#SBATCH --time=06:00:00
#SBATCH --mem=16G
#SBATCH --ntasks-per-core=1
#SBATCH --ntasks-per-node=24

module load FastQC-0.12.1 

for R1 in *_trimmed.fastq.gz; do




echo "Running FastQC on $R1"
    fastqc -o fastqc -t 1 "$R1"

done
