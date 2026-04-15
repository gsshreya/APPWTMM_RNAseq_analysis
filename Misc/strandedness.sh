#!/bin/bash
#SBATCH --job-name=infer_strandedness
#SBATCH --output=logs/infer_%j.out
#SBATCH --error=logs/infer_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --mem=4G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00

source ~/.bashrc
conda activate subread_env

featureCounts -T 4 -p -a "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/fastq/cutadapt_trimming/filtered_final.gtf" -o test_s0.txt -s 0 "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_protein/1_S1/Aligned.sortedByCoord.out.bam"
featureCounts -T 4 -p -a "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/fastq/cutadapt_trimming/filtered_final.gtf" -o test_s1.txt -s 1 "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_protein/1_S1/Aligned.sortedByCoord.out.bam"
featureCounts -T 4 -p -a "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/fastq/cutadapt_trimming/filtered_final.gtf" -o test_s2.txt -s 2 "/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_protein/1_S1/Aligned.sortedByCoord.out.bam"

