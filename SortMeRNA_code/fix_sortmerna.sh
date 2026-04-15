#!/bin/bash
#SBATCH --job-name=fix_sortmerna
#SBATCH --output=logs/fix_sortmerna_%j.log
#SBATCH --error=logs/fix_sortmerna_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --cpus-per-task=3
#SBATCH --mem=8G
#SBATCH --time=12:00:00

module load parallel

# === CONFIGURATION ===
SORTMERNA_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/SortMeRNA_data/sortmerna_output"
MAX_JOBS=3

# === FUNCTION TO SPLIT INTERLEAVED FASTQ ===
fix_sample() {
    SAMPLE_PATH="$1"
    SAMPLE_NAME=$(basename "$SAMPLE_PATH")

    for TYPE in non_rRNA rRNA; do
        FILE="$SAMPLE_PATH/${TYPE}.fq.gz"
        OUT1="$SAMPLE_PATH/${SAMPLE_NAME}_${TYPE}_R1.fq.gz"
        OUT2="$SAMPLE_PATH/${SAMPLE_NAME}_${TYPE}_R2.fq.gz"

        if [[ -f "$FILE" && ! -f "$OUT1" && ! -f "$OUT2" ]]; then
            echo "Fixing $TYPE for $SAMPLE_NAME"

            zcat "$FILE" | awk -v r1="${SAMPLE_PATH}/${SAMPLE_NAME}_${TYPE}_R1.fq" -v r2="${SAMPLE_PATH}/${SAMPLE_NAME}_${TYPE}_R2.fq" '
            {
                getline seq1; getline plus1; getline qual1;
                getline id2; getline seq2; getline plus2; getline qual2;

                print $0 RS seq1 RS plus1 RS qual1 >> r1
                print id2 RS seq2 RS plus2 RS qual2 >> r2
            }'

            gzip "${SAMPLE_PATH}/${SAMPLE_NAME}_${TYPE}_R1.fq"
            gzip "${SAMPLE_PATH}/${SAMPLE_NAME}_${TYPE}_R2.fq"

            echo "Done splitting $TYPE for $SAMPLE_NAME"
        else
            echo "Skipping $TYPE for $SAMPLE_NAME (already split or missing)"
        fi
    done
}

# === EXPORT FUNCTION AND RUN ON ALL SUBDIRECTORIES ===
export -f fix_sample

find "$SORTMERNA_DIR" -mindepth 1 -maxdepth 1 -type d | sort | parallel -j "$MAX_JOBS" fix_sample
