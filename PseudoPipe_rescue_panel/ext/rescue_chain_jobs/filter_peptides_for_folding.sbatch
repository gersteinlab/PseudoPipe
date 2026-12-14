#!/usr/bin/env bash
#SBATCH --job-name=rescue_filter
#SBATCH --partition=day
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# filter_peptides_for_folding.sbatch -- evaluate the selector's objects of ONE chromosome (RESCUE_CHR) and launch its MSA job.
#
# What it does (CPU, minutes), in order:
#   1. prepare_rescue_run.py register --verify         refuses to go on unless the frozen settings register still matches the lane
#   2. filter_peptides_for_folding.py gates      Gate S, Gate P, the object per locus, the fold tiers; exit 3 when a tier in
#                                        RESCUE_STOP_TIERS passes more than RESCUE_STOP_FACTOR x its forecast
#   3. filter_peptides_for_folding.py cds-guard     the OD-18 parent-CDS guard, per locus, when RESCUE_OD18=ON
#   4. appends a provenance block to results/chr<N>/PROVENANCE.txt
#   5. submits run_msa.sbatch: job name rescue_msa with --dependency=singleton (one MSA job at a time); with RESCUE_MSA_CHAIN=ON
#      it also waits afterany the previous chromosome's MSA job while that is still queued.
# Invocation (bin/runRescuePanel.sh chain does this):
#   sbatch --dependency=afterok:<selector array>[,afterany:<previous filter job>],singleton \
#          --export=ALL,RESCUE_CONFIG=<lane>/rescue.config,RESCUE_CHR=<N> \
#          -o logs/filter_chr<N>_%j.log scripts/filter_peptides_for_folding.sbatch
# Inputs : rescue.config (RESCUE_CHR from the environment), the selector tables under results/chr<N>/, logs/_jobids.txt
# Outputs: results/chr<N>/{objects.tsv,gateS_blocked.tsv,cds_guard.tsv,PROVENANCE.txt},
#          results/chr<N>/structure/pep/{peptide_metrics.tsv,peptides_fold.fa} (cds-guard keeps a .before_cds_guard copy of each
#          file it rewrites), logs/gates_chr<N>.log, logs/cds_guard_chr<N>.log, one line each in logs/_jobids.txt
#          and logs/PROGRESS.md
# Exit   : 0 once the MSA job is submitted; 1 when structure/msa_chunks already exists (the MSA step already ran for this
#          results tree); otherwise the exit code of register --verify or of filter_peptides_for_folding.py.
set -eo pipefail
source "${RESCUE_CONFIG:?}"
cd "$RESCUE_LANE"
set +u; [ -n "${PPR_ENV_SETUP:-}" ] && source "$PPR_ENV_SETUP"; module load miniconda >/dev/null 2>&1 || true; conda activate "$CONDA_ENV"
CH="chr${RESCUE_CHR}"
echo "[filter_peptides_for_folding:$CH] job=$SLURM_JOB_ID host=$(hostname) start=$(date -Is) results=$RESCUE_RESULTS"
[ -e "$RESCUE_RESULTS/structure/msa_chunks" ] && { echo "[filter_peptides_for_folding:$CH] REFUSE: $RESCUE_RESULTS/structure/msa_chunks exists (MSA already ran for this tree)"; exit 1; }
python3 scripts/prepare_rescue_run.py register --verify
python3 scripts/filter_peptides_for_folding.py gates --scope run 2>&1 | tee "logs/gates_${CH}.log"
if [ "${RESCUE_OD18:-OFF}" = "ON" ]; then
  python3 scripts/filter_peptides_for_folding.py cds-guard --scope run 2>&1 | tee "logs/cds_guard_${CH}.log"
fi
{ echo "chromosome=$RESCUE_CHR results=$RESCUE_RESULTS filter_job=$SLURM_JOB_ID date=$(date -Is)"
  echo "universe_md5=$(md5sum "$RESCUE_UNIVERSE" | cut -d' ' -f1) $RESCUE_UNIVERSE"
  echo "frontend_pass_md5=$(md5sum "$RESCUE_FRONTEND_PASS" | cut -d' ' -f1) $RESCUE_FRONTEND_PASS"
  echo "config_md5=$(md5sum "$RESCUE_CONFIG" | cut -d' ' -f1) register_md5=$(md5sum "$RESCUE_LANE/SETTINGS_REGISTER.md" | cut -d' ' -f1)"
  echo "a3m_reused=0 (fresh fetch)"
} >> "$RESCUE_RESULTS/PROVENANCE.txt"
# the MSA job. A job the controller has already purged cannot be a dependency, and a finished one needs none, so the
# previous chromosome's MSA job is used only while squeue still lists it.
EXP="ALL,RESCUE_CONFIG=$RESCUE_CONFIG,RESCUE_CHR=$RESCUE_CHR"
live () { squeue -h -j "$1" -o %T 2>/dev/null | grep -q .; }
DEP="singleton"
if [ "${RESCUE_MSA_CHAIN:-OFF}" = ON ]; then
  PREV=$(grep -E '^chr[^ ]+ FILTER=[0-9]+ MSA=[0-9]+' logs/_jobids.txt | tail -1 | sed -E 's/.*MSA=([0-9]+).*/\1/' || true)
  if [ -n "$PREV" ] && live "$PREV"; then DEP="afterany:$PREV,$DEP"; else echo "[filter_peptides_for_folding:$CH] previous MSA job ${PREV:-none} not queued -> singleton only"; fi
fi
J=$(sbatch --parsable --job-name=rescue_msa --dependency="$DEP" --export="$EXP" -o "logs/msa_${CH}_%j.log" scripts/run_msa.sbatch)
echo "$CH FILTER=$SLURM_JOB_ID MSA=$J jobname=rescue_msa dependency='$DEP' submitted=$(date -Is)" | tee -a logs/_jobids.txt
echo "- $(date -Is) $CH PEPTIDE FILTER done (job $SLURM_JOB_ID; $(grep -h '^\[gates\] ' "logs/gates_${CH}.log" | grep -m1 ' loci pass' | sed 's/^\[gates\] //; s/ -> .*//')); OD-18 parent-CDS guard: $(grep -h '^\[cds-guard\] ' "logs/cds_guard_${CH}.log" | grep -m1 ' objects' | sed 's/^\[cds-guard\] //'); MSA submitted MSA=$J (dependency $DEP)" >> logs/PROGRESS.md
