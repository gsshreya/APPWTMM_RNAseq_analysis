#!/bin/bash
#SBATCH --job-name=star_align_combined
#SBATCH --output=logs/star_align_combined_%j.log
#SBATCH --error=logs/star_align_combined_%j.err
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
THREADS=4                # Threads per STAR run
PARALLEL_JOBS=2          # Number of STAR jobs to run in parallel

GTF="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/Mus_musculus.GRCm39.114.filtered.gtf"
GENOME_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/STAR_proteincoding_index"

#RAW_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/fastq/" #uncomment to run STAR for RAW FASTQs
#TRIMMED_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/PolyG50_Trimmed/" #uncomment to run STAR for PolyG Trimmed FASTQs
SORTMERNA_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/SortMeRNA_data/sortmerna_output/" #uncomment to run STAR for SortMeRNA FASTQs

#OUT_RAW="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_raw_protein_proper" #uncomment to run STAR for RAW FASTQs
#OUT_TRIMMED="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_polygtrimmed_protein_proper" #uncomment to run STAR for PolyG Trimmed FASTQs
OUT_SORTMERNA="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_sortmerna_protein_proper" #uncomment to run STAR for SortMeRNA FASTQs

echo "Running $PARALLEL_JOBS STAR jobs in parallel, $THREADS threads each (total CPUs: $((PARALLEL_JOBS * THREADS)))"

# === Create output base directories ===
[[ -n "$OUT_RAW" ]] && mkdir -p "$OUT_RAW"
[[ -n "$OUT_TRIMMED" ]] && mkdir -p "$OUT_TRIMMED"
[[ -n "$OUT_SORTMERNA" ]] && mkdir -p "$OUT_SORTMERNA"

# === Function to run STAR ===
run_star() {
    TYPE=$1
    R1=$2
    SAMPLE=$3
    R2=$4
    OUTDIR=$5

    mkdir -p "$OUTDIR/$SAMPLE"
    echo "Aligning $SAMPLE ($TYPE)"

    STAR \
      --runThreadN "$THREADS" \
      --genomeDir "$GENOME_DIR" \
      --readFilesIn "$R1" "$R2" \
      --readFilesCommand zcat \
      --outFileNamePrefix "$OUTDIR/$SAMPLE/" \
      --outSAMtype BAM SortedByCoordinate \
      --quantMode GeneCounts TranscriptomeSAM \
      --sjdbGTFfile "$GTF" \
      --outSAMattributes NH HI AS nM MD

    echo "Finished $SAMPLE ($TYPE)"
}

export -f run_star
export GENOME_DIR GTF_UNZIPPED THREADS

# === Run STAR on RAW === #uncomment whole function to run STAR for RAW FASTQs
run_raw(){
find "$RAW_DIR" -name "*_R1_001.fastq.gz" | sort | while read R1; do
    SAMPLE=$(basename "$R1" _R1_001.fastq.gz)
    R2="${RAW_DIR}/${SAMPLE}_R2_001.fastq.gz"
    [[ -f "$R2" ]] && echo "RAW $R1 $SAMPLE $R2 $OUT_RAW"
done | parallel -j $PARALLEL_JOBS --delay 1 --colsep ' ' run_star {1} {2} {3} {4} {5}
}

# === Run STAR on TRIMMED === #uncomment whole function to run STAR for PolyG Trimmed FASTQs
run_trimmed(){
find "$TRIMMED_DIR" -name "*_R1_trimmed.fastq.gz" | sort | while read R1; do
    SAMPLE=$(basename "$R1" _R1_trimmed.fastq.gz)
    R2="${TRIMMED_DIR}/${SAMPLE}_R2_trimmed.fastq.gz"
    [[ -f "$R2" ]] && echo "TRIMMED $R1 $SAMPLE $R2 $OUT_TRIMMED"
done | parallel -j $PARALLEL_JOBS --delay 1 --colsep ' ' run_star {1} {2} {3} {4} {5}
}

# === Run STAR on SORTMERNA === #uncomment whole function to run STAR for SortMeRNA FASTQs
run_sortmerna(){
find "$SORTMERNA_DIR" -name "*_non_rRNA_R1.fq.gz" | sort |  while read R1; do
    SAMPLE=$(basename "$R1" _non_rRNA_R1.fq.gz)
    DIR=$(dirname "$R1")
    R2="${DIR}/${SAMPLE}_non_rRNA_R2.fq.gz"
    [[ -f "$R2" ]] && echo "SORTMERNA $R1 $SAMPLE $R2 $OUT_SORTMERNA"
done | parallel -j $PARALLEL_JOBS --delay 1 --colsep ' ' run_star {1} {2} {3} {4} {5}
}

#run_raw #uncomment to run STAR Alignment on raw fastqs
#run_trimmed #uncomment to run STAR Alignment on trimmed fastqs
#run_sortmerna #uncomment to run STAR Alignment on sortmerna fastqs

