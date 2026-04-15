#!/bin/bash
#SBATCH --job-name=sortmerna_PE
#SBATCH --output=logs/sortmerna_%j.log
#SBATCH --error=logs/sortmerna_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --cpus-per-task=30  # 5 samples x 6 threads/sample
#SBATCH --mem=32G
#SBATCH --time=06:00:00

# Load conda and activate environment
source ~/.bashrc
conda activate sortmerna_env
module load parallel

# === CONFIGURATION ===
FASTQ_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/PolyG_Trimmed"
DB_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/SortMeRNA/sortmerna/data/rRNA_databases"
OUTDIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/SortMeRNA/sortmerna_output"
THREADS=6

cd "$FASTQ_DIR"

# === Function to process one sample ===
run_sortmerna() {
    sample="$1"
    echo ">>> Processing $sample..."

    R1="${FASTQ_DIR}/${sample}_R1_trimmed.fastq.gz"
    R2="${FASTQ_DIR}/${sample}_R2_trimmed.fastq.gz"
    SAMPLE_OUT="${OUTDIR}/${sample}"
    mkdir -p "$SAMPLE_OUT"

    sortmerna \
        --ref "${DB_DIR}/silva-euk-18s-id95.fasta" \
        --ref "${DB_DIR}/silva-euk-28s-id98.fasta" \
        --ref "${DB_DIR}/rfam-5s-database-id98.fasta" \
        --ref "${DB_DIR}/rfam-5.8s-database-id98.fasta" \
        --reads "$R1" --reads "$R2" --paired_in \
        --fastx \
        --aligned "${SAMPLE_OUT}/rRNA" \
        --other "${SAMPLE_OUT}/non_rRNA" \
        --workdir "${SAMPLE_OUT}/tmp" \
        --threads "$THREADS"

    # Compress output files if they exist
    NON_RRNA="${SAMPLE_OUT}/non_rRNA.fastq"
    if [[ -f "$NON_RRNA" ]]; then
        gzip "$NON_RRNA"
    fi

    if [[ -f "${SAMPLE_OUT}/rRNA.fastq" ]]; then
        gzip "${SAMPLE_OUT}/rRNA.fastq"
    fi

    echo ">>> Finished $sample"
    echo "---------------------------------------------"
}

export -f run_sortmerna
export FASTQ_DIR DB_DIR OUTDIR THREADS

# Auto-detect all sample names
SAMPLES=$(ls *_R1_trimmed.fastq.gz | sed 's/_R1_trimmed.fastq.gz//' | sort -u)

# Run 5 samples in parallel (6 threads/sample)
parallel -j 5 run_sortmerna ::: $SAMPLES
