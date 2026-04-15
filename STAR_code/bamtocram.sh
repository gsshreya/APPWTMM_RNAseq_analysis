#!/bin/bash
#SBATCH --job-name=bamtocram
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=36:00:00
#SBATCH --output=logs/bamtocram_%j.out
#SBATCH --error=logs/bamtocram_%j.err
#SBATCH --partition=cbr_q_large

module load samtools-1.21 parallel

GENOME_REF="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/Mus_musculus.GRCm39.dna.primary_assembly.fa"
TRANSCRIPTOME_REF="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/GTF_AssemblyFiles/custom_transcriptome.fa"
BASE_DIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/STAR_Alignment/STAR_sortmerna_protein_proper"

# Index reference FASTAs if not already done
[ -f "${GENOME_REF}.fai" ] || samtools faidx "$GENOME_REF"
[ -f "${TRANSCRIPTOME_REF}.fai" ] || samtools faidx "$TRANSCRIPTOME_REF"

# === Function to convert BAMs inside a sample directory ===
convert_cram_in_sample() {
  SAMPLE_DIR="$1"
  echo "Processing $SAMPLE_DIR"

  find "$SAMPLE_DIR" -type f -name "*.bam" | parallel -j 1 '
    BAM="{}"
    if [[ "$BAM" == *toTranscriptome.out.bam ]]; then
      REF="'"$TRANSCRIPTOME_REF"'"
      SORTED_BAM="${BAM%.bam}.sorted.bam"
      CRAM_OUT="${BAM%.bam}.cram"
      echo "Sorting $BAM → $SORTED_BAM for transcriptome CRAM conversion"
      samtools sort -T tmp -o "$SORTED_BAM" "$BAM"
      [ -f "$CRAM_OUT" ] && rm -f "$CRAM_OUT"
      samtools view -C -T "$REF" -o "$CRAM_OUT" --output-fmt-option level=9 "$SORTED_BAM"
      rm "$SORTED_BAM"
    else
      REF="'"$GENOME_REF"'"
      CRAM_OUT="${BAM%.bam}.cram"
      [ -f "$CRAM_OUT" ] && rm -f "$CRAM_OUT"
      samtools view -C -T "$REF" -o "$CRAM_OUT" --output-fmt-option level=9 "$BAM"
    fi
  '
}

export -f convert_cram_in_sample
export GENOME_REF TRANSCRIPTOME_REF

# === Run on all sample directories, 5 in parallel ===
find "$BASE_DIR" -mindepth 1 -maxdepth 1 -type d | parallel -j 5 convert_cram_in_sample
