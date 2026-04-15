#!/bin/bash
#SBATCH --job-name=run_cutadapt
#SBATCH --output=logs/run_cutadapt_%j.log
#SBATCH --partition=cbr_q_small
#SBATCH --nodes=1
#SBATCH --time=06:00:00
#SBATCH --mem=16G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24

INPUT_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/fastq/"
OUTPUT_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/PolyG_Trimmed/"

source ~/.bashrc
conda activate cutadapt_env
module load parallel


# Function to run cutadapt on a pair
run_cutadapt() {
    R1="$1"
    R2="${R1/_R1_/_R2_}"
    SAMPLE=$(basename "$R1" _R1_001.fastq.gz)

    echo "Processing $SAMPLE"

    cutadapt \
        -G "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG;min_overlap=4" \
        -q 20 \
        --minimum-length=25 \
        -o "$OUTPUT_DIR/${SAMPLE}_R1_trimmed.fastq.gz" \
        -p "$OUTPUT_DIR/${SAMPLE}_R2_trimmed.fastq.gz" \
        "$INPUT_DIR/$R1" "$INPUT_DIR/$R2"
}

export -f run_cutadapt
export INPUT_DIR OUTPUT_DIR

#Run in parallel
cd "$INPUT_DIR"
ls *_R1_001.fastq.gz | parallel -j 24 run_cutadapt {}

