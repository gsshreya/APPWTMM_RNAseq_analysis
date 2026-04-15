#!/bin/bash
#SBATCH --job-name=kallisto_index
#SBATCH --output=logs/kallisto_index_%j.log
#SBATCH --error=logs/kallisto_index_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00

kallisto index -i Mus_musculus.GRCm39.idx Mus_musculus.GRCm39.cdna.all.fa

