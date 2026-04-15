#!/bin/bash
#SBATCH --job-name=rsem_parallel_gnu
#SBATCH --output=logs/rsem_parallel_gnu_%j.out
#SBATCH --error=logs/rsem_parallel_gnu_%j.err
#SBATCH --partition=cbr_q_huge
#SBATCH --cpus-per-task=24
#SBATCH --mem=48G
#SBATCH --time=24:00:00

module load rsem
module load parallel
module load perl/5.36.0

SAMPLES_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_sortmerna_protein_proper"
RSEM_INDEX="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/RSEM_Index/GRCm39_RSEM"
OUTPUT_BASE="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/RSEM_Output"

JOBS=6  # Run 4 samples in parallel

SAMPLE_FOLDERS=($(ls -d "$SAMPLES_DIR"/* | sort))

run_rsem() {
  SAMPLE_FOLDER=$1
  SAMPLE_NAME=$(basename "$SAMPLE_FOLDER")
  BAM_FILE="$SAMPLE_FOLDER/Aligned.toTranscriptome.out.bam"
  OUT_DIR="$OUTPUT_BASE/$SAMPLE_NAME"
  mkdir -p "$OUT_DIR"

  echo "â–¶ Starting RSEM for sample: $SAMPLE_NAME"

  rsem-calculate-expression \
    --bam \
    --paired-end \
    --strandedness reverse \
    --no-bam-output \
    --num-threads 4 \
    "$BAM_FILE" \
    "$RSEM_INDEX" \
    "$OUT_DIR/$SAMPLE_NAME"

  echo "âœ… Finished RSEM for sample: $SAMPLE_NAME"

  # Cleanup RSEM temp files in output directory
  find "$OUT_DIR" -maxdepth 1 -type d -name "rsem-tmp.*" -exec rm -rf {} +

  echo "í ¾í·¹ Cleaned temp files for $SAMPLE_NAME"
}

export -f run_rsem
export RSEM_INDEX OUTPUT_BASE

printf "%s\n" "${SAMPLE_FOLDERS[@]}" | tail -n +3 | parallel -j $JOBS run_rsem {}
