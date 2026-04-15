#!/bin/bash
#SBATCH --job-name=cibersortx_smode
#SBATCH --output=logs/cibersortx_smode_%j.log
#SBATCH --error=logs/cibersortx_smode_%j.err
#SBATCH --partition=cbr_q_small
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00

# === Config ===
SIF_PATH="/home/yourusername/containers/CIBERSORTx.sif"  # Path to CIBERSORTx Singularity image (needs to be installed)
TOKEN="<YOUR_API_TOKEN>"  # Replace with real token

MIXTURE="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data/cibersortx_input_CPM_matrix.tsv"     # TPM or CPM matrix
SIGMATRIX="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data/cibersortx_signature_matrix_HIP.tsv"    # Precomputed signature matrix
OUTDIR="/gpfs/data/user/shweta_lab/data/RNA_seq/Smitha_June2025/data/CIBERSORTx_data/CIBERSORTx_SMode_Output"
mkdir -p "$OUTDIR"

# === Run CIBERSORTx (S-Mode, Absolute, No Quantile Norm) ===
singularity exec "$SIF_PATH" CIBERSORTx \
  --token "$TOKEN" \
  --mixture "$MIXTURE" \
  --sigmatrix "$SIGMATRIX" \
  --job_type S \
  --QN FALSE \
  --absolute TRUE \
  --output "$OUTDIR"

echo "CIBERSORTx S-Mode run completed (QN=FALSE, ABS=TRUE)"
