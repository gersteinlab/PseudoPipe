#!/bin/bash
#SBATCH --job-name=seed_search
#SBATCH --output=logs/mmseqs2_%A_%a.out
#SBATCH --error=logs/mmseqs2_%A_%a.err
#SBATCH --array=0-23
#SBATCH --time=6:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
#SBATCH --partition=day
# ==============================================================================
# seed_search.sbatch -- the MMseqs2 seed search of one chromosome (one SLURM array task per chromosome).
#
# What it does: runs seed_search.py, a translated MMseqs2 search of every human protein against the soft-masked
# chromosome sequence, and writes the hit table that PseudoPipe stages 0-6 (stages_0_6.sbatch) start from.
# Invoked by bin/runSeed.sh, which overrides the array, the resources and the log paths above on the command line:
#   sbatch --array=<tasks> --cpus-per-task=8 --mem=64G --time=6:00:00 -o logs/mmseqs2_%A_%a.out -e ... seed_search.sbatch
# Array index -> chromosome: 0-21 -> chr1-22, 22 -> X, 23 -> Y (MT is not searched).
# Inputs (bin/env.sh): Pseudopipe_rescue_REF_DIR/Homo_sapiens.GRCh38.pep.all.fa, Pseudopipe_rescue_REF_DIR/chromosomes/Homo_sapiens.GRCh38.dna_sm.chromosome.<N>.fa,
#   the module Pseudopipe_rescue_SEED_DIR/seed_search.py; search parameters: sensitivity 7.5, 3 profile iterations, E < 0.1, ORFs >= 15 aa.
# Output: Pseudopipe_rescue_SEED_OUT/output/chr<N>/chr<N>.mmseqs2.hits.tsv (the MMseqs2 databases stay beside it); a 'chr<N>: N hits' line.
# Exit codes: 1 when the chromosome FASTA is missing; seed_search.py's code when it fails; 0 otherwise (a missing hit
#   table is reported as a WARNING line). Runtime: chr21 about 30 min on 8 CPUs; chr1 and chr2 2-3 h.
# ==============================================================================

set -euo pipefail

CHROMS=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y)
CHR_ID="${CHROMS[$SLURM_ARRAY_TASK_ID]}"

PROTEIN_FASTA="${Pseudopipe_rescue_REF_DIR:?source bin/env.sh first}/Homo_sapiens.GRCh38.pep.all.fa"
CHR_FASTA="${Pseudopipe_rescue_REF_DIR}/chromosomes/Homo_sapiens.GRCh38.dna_sm.chromosome.${CHR_ID}.fa"
SCRIPT_DIR="${Pseudopipe_rescue_SEED_DIR:?}"
OUTPUT_DIR="${Pseudopipe_rescue_SEED_OUT:?}/output/chr${CHR_ID}"

THREADS=${SLURM_CPUS_PER_TASK:-8}
SENSITIVITY=7.5
ITERATIONS=3
EVALUE=0.1
MIN_ORF_LENGTH=15

echo "=============================================================="
echo "MMseqs2 search — chr${CHR_ID}  (array task ${SLURM_ARRAY_TASK_ID})"
echo "=============================================================="
echo "Start:    $(date)"
echo "Host:     $(hostname)"
echo "Genome:   ${CHR_FASTA}"
echo "Output:   ${OUTPUT_DIR}"
echo "=============================================================="

set +u
[ -n "${ENV_SETUP:-}" ] && source "$ENV_SETUP"
module load miniconda 2>/dev/null || true
conda activate "${CONDA_ENV:-pseudopipe_rescue}"
set -u

if [[ ! -f "${CHR_FASTA}" ]]; then
    echo "ERROR: Genome not found: ${CHR_FASTA}"
    exit 1
fi

mkdir -p "${OUTPUT_DIR}"

python "${SCRIPT_DIR}/seed_search.py" \
    --protein "${PROTEIN_FASTA}" \
    --genome "${CHR_FASTA}" \
    --output "${OUTPUT_DIR}" \
    --chr "${CHR_ID}" \
    --threads "${THREADS}" \
    --sensitivity "${SENSITIVITY}" \
    --iterations "${ITERATIONS}" \
    --evalue "${EVALUE}" \
    --min-orf-length "${MIN_ORF_LENGTH}"

OUTPUT_FILE="${OUTPUT_DIR}/chr${CHR_ID}.mmseqs2.hits.tsv"
if [[ -f "${OUTPUT_FILE}" ]]; then
    N_HITS=$(wc -l < "${OUTPUT_FILE}")
    echo ""
    echo "chr${CHR_ID}: ${N_HITS} hits"
else
    echo "WARNING: Output not found: ${OUTPUT_FILE}"
fi

echo "End: $(date)"
