#!/bin/bash
#SBATCH --job-name=featurecounts_all
#SBATCH --output=logs/featurecounts_all_%j.log
#SBATCH --error=logs/featurecounts_all_%j.err
#SBATCH --partition=cbr_q_huge
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=32G
#SBATCH --time=08:00:00

# === Load Conda ===
source ~/.bashrc
conda activate subread_env

# === Config ===
THREADS=6
GTF_FILE="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/Mus_musculus.GRCm39.114.filtered.gtf"

# === Input STAR-aligned BAM directory ===
INPUT_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_sortmerna_protein_proper"

# === Base output directory ===
BASE_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data"
LABEL=$(basename "$INPUT_DIR")
OUTPUT_DIR="${BASE_DIR}/FeatureCounts_Output/${LABEL}"
mkdir -p "$OUTPUT_DIR"

# === Process each sample directory ===
echo ">>> Processing STAR directory: $INPUT_DIR"

find "$INPUT_DIR" -mindepth 1 -maxdepth 1 -type d | sort | while read SAMPLE_DIR; do
    SAMPLE=$(basename "$SAMPLE_DIR")
    BAM="${SAMPLE_DIR}/Aligned.sortedByCoord.out.bam"

    # Skip if BAM doesn't exist
    if [[ ! -f "$BAM" ]]; then
        echo "Skipping $SAMPLE: BAM not found"
        continue
    fi

    OUTDIR="${OUTPUT_DIR}/${SAMPLE}"
    mkdir -p "$OUTDIR"

    echo "Running featureCounts for $SAMPLE"

    featureCounts \
        -T "$THREADS" \
        -a "$GTF_FILE" \
        -o "${OUTDIR}/${SAMPLE}_featurecounts.txt" \
        -p -B -C \
        -s 2 \
        "$BAM"

    echo "Done with $SAMPLE"
done
