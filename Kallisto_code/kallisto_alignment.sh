#!/bin/bash
#SBATCH --job-name=kallisto_alignment
#SBATCH --output=logs/kallisto_alignment_%j.log
#SBATCH --error=logs/kallisto_alignment_%j.err
#SBATCH --partition=cbr_q_large
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=24:00:00

# === Load Conda and Modules ===
source ~/.bashrc
conda activate kallisto_env
module load parallel

# === Config ===
THREADS=4               # Threads per Kallisto job
PARALLEL_JOBS=3         # Number of jobs in parallel

KALLISTO_INDEX="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/Mus_musculus.GRCm39.idx"

#RAW_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/fastq/"  # uncomment to run RAW
#TRIMMED_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/PolyG50_Trimmed/"  # uncomment to run PolyG
SORTMERNA_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/SortMeRNA_data/sortmerna_output/"  # uncomment to run SortMeRNA

#OUT_RAW="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/Kallisto/raw"  # uncomment to run RAW
#OUT_TRIMMED="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/Kallisto/polyg"  # uncomment to run PolyG
OUT_SORTMERNA="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/Kallisto/sortmerna"  # uncomment to run SortMeRNA

[[ -n "$OUT_RAW" ]] && mkdir -p "$OUT_RAW"
[[ -n "$OUT_TRIMMED" ]] && mkdir -p "$OUT_TRIMMED"
[[ -n "$OUT_SORTMERNA" ]] && mkdir -p "$OUT_SORTMERNA"

# === Function to run Kallisto quant ===
run_kallisto_quant() {
    TYPE=$1
    R1=$2
    SAMPLE=$3
    R2=$4
    OUTDIR=$5

    echo "Running Kallisto quant for $SAMPLE ($TYPE)"
    mkdir -p "$OUTDIR/$SAMPLE"

    kallisto quant \
      -i "$KALLISTO_INDEX" \
      -o "$OUTDIR/$SAMPLE" \
      -t "$THREADS" \
      --bias \
      "$R1" "$R2"

    echo "Finished Kallisto quant for $SAMPLE ($TYPE)"
}

export -f run_kallisto_quant
export KALLISTO_INDEX THREADS

# === Run Kallisto on RAW ===
run_raw(){
find "$RAW_DIR" -name "*_R1_001.fastq.gz" | sort | while read R1; do
    SAMPLE=$(basename "$R1" _R1_001.fastq.gz)
    R2="${RAW_DIR}/${SAMPLE}_R2_001.fastq.gz"
    [[ -f "$R2" ]] && echo "RAW $R1 $SAMPLE $R2 $OUT_RAW"
done | parallel -j $PARALLEL_JOBS --delay 1 --colsep ' ' run_kallisto_quant {1} {2} {3} {4} {5}
}

# === Run Kallisto on TRIMMED ===
run_trimmed(){
find "$TRIMMED_DIR" -name "*_R1_trimmed.fastq.gz" | sort | while read R1; do
    SAMPLE=$(basename "$R1" _R1_trimmed.fastq.gz)
    R2="${TRIMMED_DIR}/${SAMPLE}_R2_trimmed.fastq.gz"
    [[ -f "$R2" ]] && echo "TRIMMED $R1 $SAMPLE $R2 $OUT_TRIMMED"
done | parallel -j $PARALLEL_JOBS --delay 1 --colsep ' ' run_kallisto_quant {1} {2} {3} {4} {5}
}

# === Run Kallisto on SORTMERNA ===
run_sortmerna(){
find "$SORTMERNA_DIR" -name "*_non_rRNA_R1.fq.gz" | sort | while read R1; do
    SAMPLE=$(basename "$R1" _non_rRNA_R1.fq.gz)
    DIR=$(dirname "$R1")
    R2="${DIR}/${SAMPLE}_non_rRNA_R2.fq.gz"
    [[ -f "$R2" ]] && echo "SORTMERNA $R1 $SAMPLE $R2 $OUT_SORTMERNA"
done | parallel -j $PARALLEL_JOBS --delay 1 --colsep ' ' run_kallisto_quant {1} {2} {3} {4} {5}
}

#run_raw         # uncomment to run Kallisto quant on raw fastqs
#run_trimmed     # uncomment to run Kallisto quant on trimmed fastqs
#run_sortmerna   # uncomment to run Kallisto quant on sortmerna fastqs
