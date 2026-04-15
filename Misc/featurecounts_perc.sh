#!/bin/bash
#SBATCH --job-name=fc_star_summary_all
#SBATCH --output=logs/fc_star_summary_all_%j.out
#SBATCH --error=logs/fc_star_summary_all_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=6

# === Load environment ===
module load parallel

# === Base path ===
BASE_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data"
OUT_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/analysis/summaries"

# === STAR and FeatureCounts directory mapping ===
declare -A STAR_DIRS=(
  [raw]="STAR_Alignment/STAR_raw_protein_proper"
  [trimmed]="STAR_Alignment/STAR_polygtrimmed_protein_proper"
  [sortmerna]="STAR_Alignment/STAR_sortmerna_protein_proper"
)

declare -A FC_DIRS=(
  [raw]="FeatureCounts_Output/STAR_raw_protein_proper"
  [trimmed]="FeatureCounts_Output/STAR_polygtrimmed_protein_proper"
  [sortmerna]="FeatureCounts_Output/STAR_sortmerna_protein_proper"
)

# === Function to process one sample ===
process_sample() {
    condition=$1
    sample=$2
    star_path=$3
    fc_path=$4
    out_csv=$5

    log_file="${star_path}/${sample}/Log.final.out"
    fc_counts="${fc_path}/${sample}/${sample}_featurecounts.txt"

    if [[ -f "$log_file" && -f "$fc_counts" ]]; then
        total_reads=$(awk '/Number of input reads/ {print $NF}' "$log_file")
        fc_summary="${fc_counts}.summary"
        assigned_reads=$(awk -F '\t' '$1 == "Assigned" {print $2}' "$fc_summary")



        if [[ "$total_reads" -gt 0 ]]; then
            percent=$(awk -v a="$assigned_reads" -v b="$total_reads" 'BEGIN {printf "%.2f", (a/b)*100}')
        else
            percent="NA"
        fi

        echo "$sample,$total_reads,$assigned_reads,$percent" >> "$out_csv"
    else
        echo "$sample,NA,NA,NA" >> "$out_csv"
    fi
}

export -f process_sample

# === Loop over each condition ===
for condition in raw trimmed sortmerna; do
    star_path="${BASE_DIR}/${STAR_DIRS[$condition]}"
    fc_path="${BASE_DIR}/${FC_DIRS[$condition]}"
    out_csv="${OUT_DIR}/fc_vs_star_assignment_protein_${condition}.csv"

    echo "Sample,Total_Input_Reads,Assigned_Reads,Assigned_Percent" > "$out_csv"

    samples=()
    for sample_dir in "$star_path"/*/; do
        sample=$(basename "$sample_dir")
        samples+=("$sample")
    done

    parallel --jobs "$SLURM_CPUS_PER_TASK" \
        process_sample "$condition" {} "$star_path" "$fc_path" "$out_csv" ::: "${samples[@]}"

    echo "Finished condition: $condition → $out_csv"
done
