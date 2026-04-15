#!/bin/bash
#SBATCH --job-name=fastqc_parallel
#SBATCH --output=logs/fastqc_parallel_%j.log
#SBATCH --error=logs/fastqc_parallel_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --nodes=1
#SBATCH --time=06:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=12

module load FastQC-0.12.1
module load parallel

# === Directories ===
BASE_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/fastq/sortmerna_output"
OUT_DIR="${BASE_DIR}/fastqc"
mkdir -p "$OUT_DIR"

# === FastQC Function ===
run_fastqc() {
    FILE="$1"
    BASENAME=$(basename "$FILE")
    TMPDIR="${OUT_DIR}/tmp_${BASENAME%.fq.gz}"
    mkdir -p "$TMPDIR"

    echo "?? Running FastQC on $FILE ? $TMPDIR"
    fastqc -o "$TMPDIR" -t 1 "$FILE"

    HTML="${TMPDIR}/${BASENAME%.fq.gz}_fastqc.html"
    ZIP="${TMPDIR}/${BASENAME%.fq.gz}_fastqc.zip"

    if [[ -f "$HTML" && -f "$ZIP" ]]; then
        mv "$HTML" "$OUT_DIR/"
        mv "$ZIP"  "$OUT_DIR/"
        rm -r "$TMPDIR"
        echo "? Finished: ${BASENAME}"
    else
        echo "? FastQC failed for $FILE"
    fi
}

export -f run_fastqc
export OUT_DIR BASE_DIR

# === Find ALL non-rRNA files ===
FILES=($(find "$BASE_DIR" -mindepth 2 -maxdepth 2 \
    -type f \( -name "*non_rRNA_R1.fq.gz" -o -name "*non_rRNA_R2.fq.gz" \) \
    ! -path "${OUT_DIR}/*" | sort))

# === Run FastQC in parallel ===
parallel -j 12 run_fastqc ::: "${FILES[@]}"
