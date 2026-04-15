#!/bin/bash
#SBATCH --job-name=star_2pass_sortmerna
#SBATCH --output=logs/star_2pass_sortmerna_%j.log
#SBATCH --error=logs/star_2pass_sortmerna_%j.err
#SBATCH --partition=cbr_q_huge
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=32G
#SBATCH --time=36:00:00

# === Load Conda and Modules ===
source ~/.bashrc
conda activate star_env
module load parallel

# === Config ===
THREADS=4
PARALLEL_JOBS=6   # 6 × 4 = 24 threads total
TMPDIR_BASE="/tmp"

GENOME_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/STAR_proteincoding_index"
SORTMERNA_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/SortMeRNA_Output/sortmerna_output/"
FIRST_PASS_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_sortmerna_protein_proper"
OUT_SORTMERNA="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_sortmerna_protein_2ndpass"

mkdir -p "$OUT_SORTMERNA"

# === Collect SJ.out.tab Files from all first-pass sample folders ===
SJ_FILES=$(find "$FIRST_PASS_DIR" -name "SJ.out.tab" | tr '\n' ' ')

# === STAR Second Pass Function ===
run_star_second_pass() {
    R1=$1
    SAMPLE=$2
    R2=$3
    OUTDIR=$4


    mkdir -p "$OUTDIR/$SAMPLE"
    echo "2nd pass: Aligning $SAMPLE"

    STAR \
      --runThreadN "$THREADS" \
      --genomeDir "$GENOME_DIR" \
      --readFilesIn "$R1" "$R2" \
      --readFilesCommand zcat \
      --outFileNamePrefix "$OUTDIR/$SAMPLE/" \
      --outSAMtype BAM SortedByCoordinate \
      --quantMode GeneCounts TranscriptomeSAM \
      --outSAMattributes NH HI AS nM MD \
      --sjdbFileChrStartEnd $SJ_FILES \
      --outBAMcompression 10

    echo "2nd pass complete for $SAMPLE"

    rm -rf "$TMPDIR_SAMPLE"
}

export -f run_star_second_pass
export GENOME_DIR THREADS SJ_FILES TMPDIR_BASE

# === Run STAR Second Pass in Parallel ===
find "$SORTMERNA_DIR" -name "*_non_rRNA_R1.fq.gz" | sort | while read R1; do
    SAMPLE=$(basename "$R1" _non_rRNA_R1.fq.gz)
    DIR=$(dirname "$R1")
    R2="${DIR}/${SAMPLE}_non_rRNA_R2.fq.gz"
    [[ -f "$R2" ]] && echo "$R1 $SAMPLE $R2 $OUT_SORTMERNA"
done | parallel -j $PARALLEL_JOBS --delay 1 --colsep ' ' run_star_second_pass {1} {2} {3} {4}
