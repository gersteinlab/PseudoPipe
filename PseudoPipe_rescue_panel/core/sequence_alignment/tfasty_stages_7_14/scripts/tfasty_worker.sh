#!/bin/bash
#
# TFASTY Worker - SLURM Job Array Task Script
#
# This script is called by SLURM for each array task. It sets up the
# environment and calls the Python worker with appropriate arguments.
#
# Required arguments (passed from fasta_align_stage_parallel.py):
#   $1 - Chromosome ID
#   $2 - Strand (plus/minus)
#   $3 - Manifest directory (containing chunk_N.txt files)
#   $4 - Extended FASTA path
#   $5 - Protein FASTA path
#   $6 - Output directory (for partial results)
#   $7 - tfasty36 executable path
#   $8 - Pipeline root directory
#
# Environment variable:
#   SLURM_ARRAY_TASK_ID - Task index (1-based)

set -e  # Exit on error

# Parse arguments
CHR=$1
STRAND=$2
MANIFEST_DIR=$3
EXTENDED_FA=$4
PROTEIN_FA=$5
OUTPUT_DIR=$6
TFASTY36_PATH=${7:-tfasty36}
PIPELINE_ROOT=$8

TASK_ID=$SLURM_ARRAY_TASK_ID
MANIFEST="${MANIFEST_DIR}/chunk_${TASK_ID}.txt"

# Log task info
echo "========================================="
echo "TFASTY Worker Task ${TASK_ID}"
echo "Chromosome: ${CHR}, Strand: ${STRAND}"
echo "Manifest: ${MANIFEST}"
echo "Started: $(date)"
echo "Node: ${SLURMD_NODENAME:-local}"
echo "========================================="

# Verify manifest exists
if [ ! -f "$MANIFEST" ]; then
    echo "ERROR: Manifest file not found: $MANIFEST"
    exit 1
fi

# Set up environment
[ -n "${PPR_ENV_SETUP:-}" ] && source "$PPR_ENV_SETUP"
module load miniconda 2>/dev/null || true
conda activate "${CONDA_ENV:-genomics_toolkit}" 2>/dev/null || true

# Verify Python is available
if ! command -v python &> /dev/null; then
    echo "ERROR: Python not found in environment"
    exit 1
fi

# Change to pipeline root if provided
if [ -n "$PIPELINE_ROOT" ] && [ -d "$PIPELINE_ROOT" ]; then
    cd "$PIPELINE_ROOT"
fi

# Run Python worker
python modules/tfasty_worker.py \
    --chr "$CHR" \
    --strand "$STRAND" \
    --manifest "$MANIFEST" \
    --extended-fa "$EXTENDED_FA" \
    --protein-fa "$PROTEIN_FA" \
    --output-dir "$OUTPUT_DIR" \
    --task-id "$TASK_ID" \
    --tfasty36-path "$TFASTY36_PATH"

exit_code=$?

echo ""
echo "========================================="
echo "Task ${TASK_ID} completed at $(date)"
echo "Exit code: ${exit_code}"
echo "========================================="

exit $exit_code

