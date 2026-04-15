#!/bin/bash
#SBATCH --job-name=kallisto_summary
#SBATCH --output=logs/kallisto_summary_%j.out
#SBATCH --error=logs/kallisto_summary_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=00:15:00
#SBATCH --mem=4G

BASE_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/Kallisto_Alignment/kallisto_sortmerna"
OUTDIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis"
OUTFILE="${OUTDIR}/kallisto_summary_sortmerna.csv"

source ~/.bashrc
conda activate kallisto_env

echo "Sample,Input_Reads,Pseudoaligned_Reads,Pseudoaligned_Percent,Unique_Reads,Unique_Percent,Multimapped_Reads,Multimapped_Percent,Estimated_Counts,Estimated_Counts_Percent" > "$OUTFILE"

for dir in "$BASE_DIR"/*/; do
    sample=$(basename "$dir")
    info_file="${dir}/run_info.json"
    abundance_file="${dir}/abundance.tsv"

    [[ ! -f "$info_file" || ! -f "$abundance_file" ]] && continue

    input_reads=$(jq '.n_processed' "$info_file")
    pseudoaligned=$(jq '.n_pseudoaligned' "$info_file")
    unique=$(jq '.n_unique' "$info_file")
    multimapped=$((pseudoaligned - unique))

    pseudo_pct=$(awk -v a="$pseudoaligned" -v b="$input_reads" 'BEGIN {printf "%.2f", (a/b)*100}')
    unique_pct=$(awk -v a="$unique" -v b="$input_reads" 'BEGIN {printf "%.2f", (a/b)*100}')
    multi_pct=$(awk -v a="$multimapped" -v b="$input_reads" 'BEGIN {printf "%.2f", (a/b)*100}')

    est_counts=$(awk 'NR>1 {sum+=$4} END{printf "%.0f", sum}' "$abundance_file")
    est_pct=$(awk -v a="$est_counts" -v b="$input_reads" 'BEGIN {printf "%.2f", (a/b)*100}')

    echo "$sample,$input_reads,$pseudoaligned,$pseudo_pct,$unique,$unique_pct,$multimapped,$multi_pct,$est_counts,$est_pct" >> "$OUTFILE"
done
