#!/usr/bin/env bash
#SBATCH --job-name=rescue_assign
#SBATCH --partition=day
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# assign_structure_calls.sbatch -- CALL: the structure call for every object of a chromosome (assign_structure_calls.py applies the frozen
# fold-recognition rule to the chromosome's models and Foldseek hits), then the chromosome's follow-up (report_chromosome.sh:
# per-candidate timing and the per-chromosome positives table).
# Invocation (by run_msa.sbatch, afterok the Foldseek job):
#   sbatch --dependency=afterok:<foldrec job> --export=ALL,RESCUE_CONFIG=<lane>/rescue.config,RESCUE_CHR=<N> \
#          -o results/chr<N>/structure/logs/call_%j.log scripts/assign_structure_calls.sbatch
# Inputs : structure/pep/peptide_metrics.tsv, structure/fold/ (the models), structure/foldrec/foldrec_hits.tsv
# Outputs: structure/calls.tsv, structure/logs/call.log, a PROGRESS.md line with the CALL counts (column 38 of calls.tsv),
#          then report_chromosome.sh's outputs
# Exit   : 0; 1 when assign_structure_calls.py or report_chromosome.sh fails (a STOP line in PROGRESS.md). 4 CPU / 16 G so that the
#          reporting step (SwissProt + RepeatMasker tables in memory) fits.
set -eo pipefail
source "${RESCUE_CONFIG:?}"
cd "$RESCUE_LANE"
W="$RESCUE_RESULTS/structure"
CH="chr${RESCUE_CHR}"
set +u; [ -n "${PPR_ENV_SETUP:-}" ] && source "$PPR_ENV_SETUP"; module load miniconda >/dev/null 2>&1 || true; conda activate "$CONDA_ENV"
set +e        # the status of assign_structure_calls.py is read from PIPESTATUS so that a failure writes its STOP line
python3 scripts/assign_structure_calls.py --peptides "$W/pep/peptide_metrics.tsv" --fold-dir "$W/fold" \
    --foldrec "$W/foldrec/foldrec_hits.tsv" --out "$W/calls.tsv" 2>&1 | tee "$W/logs/call.log"
RC=${PIPESTATUS[0]}
set -e
[ "$RC" -eq 0 ] || { echo "- $(date -Is) **STOP** $CH CALL FAILED (job $SLURM_JOB_ID, rc=$RC) -- see $W/logs/call.log" >> logs/PROGRESS.md; exit 1; }
echo "- $(date -Is) $CH CALL done (job $SLURM_JOB_ID): $(cut -f38 "$W/calls.tsv" | tr -d '\r' | tail -n+2 | sort | uniq -c | tr '\n' ';')" >> logs/PROGRESS.md
if [ -f "$RESCUE_SCRIPTS/report_chromosome.sh" ]; then bash "$RESCUE_SCRIPTS/report_chromosome.sh" DONE || { rc=$?; echo "- $(date -Is) **STOP** $CH reporting hook (report_chromosome.sh) FAILED rc=$rc (job $SLURM_JOB_ID)" >> logs/PROGRESS.md; exit 1; }; fi
