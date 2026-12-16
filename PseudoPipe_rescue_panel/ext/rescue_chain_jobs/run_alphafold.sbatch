#!/usr/bin/env bash
#SBATCH --job-name=rescue_fold
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --gpus=1
# run_alphafold.sbatch -- AlphaFold2 models (ColabFold) for one chunk of a chromosome's MSAs: GPU array task i folds msa_chunks/chunk_i into a
# fresh fold_chunks/chunk_i. Submitted by run_msa.sbatch (and by refold_missing.sh for incomplete chunks) with the GPU partition and
# constraint from rescue.config:
#   sbatch --array=0-<N>%<K> --partition=<gpu> [--constraint=<model>] --export=ALL,RESCUE_CONFIG=<cfg>,RESCUE_CHR=<N> \
#          -o chr<N>/structure/logs/fold_%A_%a.log run_alphafold.sbatch
# Inputs : chr<N>/structure/msa_chunks/chunk_<i>/*.a3m; COLABFOLD_PY and COLABFOLD_DATA (config/cluster.env via bin/env.sh,
#          carried into the job by --export=ALL).
# Outputs: chr<N>/structure/fold_chunks/chunk_<i>/ (the ColabFold models; *_unrelaxed_rank_001_*.pdb is read downstream),
#          structure/logs/gpu_<array>_<i>.txt; on a broken GPU structure/logs/badgpu/<array>_<i>.tsv and a WARNING line in logs/PROGRESS.md.
# Exit   : 0 chunk folded and reconciled (n(a3m) == n(rank_001)); 75 the task landed on a broken GPU (it held that GPU until its sibling
#          tasks had finished, so none of them could land on it; run_foldseek.sbatch's bounded retry refolds the chunk elsewhere); 1 the GPU
#          model does not match RESCUE_GPU_MODEL_CHECK (default: RESCUE_GPU_CONSTRAINT; empty = any GPU model), or the fold did not reconcile.
# The fold parameters (ColabFold 1.5.5: --num-models 3 --num-recycle 3 --model-type alphafold2_ptm --rank plddt) are the version of record.
set -eo pipefail
source "${RESCUE_CONFIG:?}"
W="$RESCUE_RESULTS/structure"; i="${SLURM_ARRAY_TASK_ID:?}"
IN="$W/msa_chunks/chunk_$i"; OUT="$W/fold_chunks/chunk_$i"
CH="chr${RESCUE_CHR}"
echo "[fold:$CH] job=${SLURM_ARRAY_JOB_ID}_$i host=$(hostname) start=$(date -Is)"
# GPU preflight. A task that lands on a broken GPU (a) records the node (logs/badgpu/), (b) writes a WARNING line, (c) holds the GPU
# until its siblings have finished -- a freed slot would otherwise take the next pending task of the array -- and (d) exits 75.
GPULOG="$W/logs/gpu_${SLURM_ARRAY_JOB_ID}_${i}.txt"
if ! nvidia-smi -L > "$GPULOG" 2>&1; then
  cat "$GPULOG"
  H=$(hostname -s); BAD="$W/logs/badgpu"; mkdir -p "$BAD"
  printf '%s\tgpu=%s\t%s\tjob=%s_%s\t%s\n' "$H" "${SLURM_JOB_GPUS:-?}" "$(head -1 "$GPULOG")" "$SLURM_ARRAY_JOB_ID" "$i" "$(date -Is)" > "$BAD/${SLURM_ARRAY_JOB_ID}_$i.tsv"
  echo "- $(date -Is) WARNING $CH FOLD task ${SLURM_ARRAY_JOB_ID}_$i landed on a BROKEN GPU ($H gpu ${SLURM_JOB_GPUS:-?}: $(head -1 "$GPULOG")); it holds that GPU until its siblings finish, then exits 75; chunk $i is refolded by the run_foldseek.sbatch retry (node excluded)" >> "$RESCUE_LANE/logs/PROGRESS.md"
  T0=$SECONDS; MAXH=${RESCUE_BADGPU_HOLD_MAX:-18000}
  while [ $((SECONDS - T0)) -lt "$MAXH" ]; do
    sleep 60
    Q=$(squeue -h -j "$SLURM_ARRAY_JOB_ID" -o '%K %T' 2>/dev/null) || continue      # a failed poll never releases the hold
    alive=0
    while read -r k st; do
      [ -z "$k" ] && continue
      [ "$k" = "$i" ] && continue
      [ -e "$BAD/${SLURM_ARRAY_JOB_ID}_$k.tsv" ] && continue                          # another blocker of this array
      alive=1
    done <<< "$Q"
    [ "$alive" = 0 ] && break
  done
  echo "[fold:$CH] broken-GPU hold released after $((SECONDS - T0)) s; chunk $i NOT folded here"; exit 75
fi
cat "$GPULOG"
# The model check follows the --constraint (reference run: a100 on every fold job); an empty constraint accepts any GPU model.
# grep -E, so a SLURM OR-constraint such as "a100|h100" accepts either model.
GPU_CHECK="${RESCUE_GPU_MODEL_CHECK-$RESCUE_GPU_CONSTRAINT}"
[ -z "$GPU_CHECK" ] || grep -qiE "$GPU_CHECK" "$GPULOG" || { echo "[fold:$CH] GPU model does not match '$GPU_CHECK' -- refusing (leave GPU_CONSTRAINT empty, or set RESCUE_GPU_MODEL_CHECK=, to accept any GPU model)"; exit 1; }
echo "[fold:$CH] GPU model: $(sed -n 's/^GPU [0-9]*: \(.*\) (UUID.*/\1/p' "$GPULOG" | sort -u | paste -sd, -)"
CFPY=${COLABFOLD_PY:?COLABFOLD_PY unset -- set COLABFOLD_ROOT or COLABFOLD_PY in config/cluster.env}
DATA=${COLABFOLD_DATA:?COLABFOLD_DATA unset -- set COLABFOLD_ROOT or COLABFOLD_DATA in config/cluster.env}
export MPLBACKEND=agg TF_FORCE_UNIFIED_MEMORY=1 XLA_PYTHON_CLIENT_MEM_FRACTION=4.0
mkdir -p "$OUT"
echo "[fold:$CH] $(date +%H:%M:%S) host=$(hostname) msa=$IN ($(find "$IN" -maxdepth 1 -name '*.a3m' | wc -l) a3m)"
"$CFPY" -m colabfold.batch \
    --data "$DATA" \
    --num-models 3 --num-recycle 3 --model-type alphafold2_ptm --rank plddt \
    "$IN" "$OUT"
# reconcile n(a3m) == n(rank_001 pdb): ColabFold resumes on the jobname alone and reports success when it skips a model, so a stale
# or missing model shows up here as a count that does not match (jobnames carry sha1(peptide), so a skip is a byte-identical peptide)
NA=$(find "$IN" -maxdepth 1 -name '*.a3m' | wc -l)
NP=$(find "$OUT" -maxdepth 1 -name '*_unrelaxed_rank_001_*.pdb' | wc -l)
echo "[fold:$CH] a3m=$NA rank_001_pdb=$NP"
[ "$NA" -eq "$NP" ] || { echo "[fold:$CH] RECONCILE FAILED"; exit 1; }
echo "[fold:$CH] chunk $i done end=$(date -Is)"
