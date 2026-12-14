#!/usr/bin/env bash
# refold_missing.sh -- refold the incomplete chunks of one chromosome, then run Foldseek + reconcile (run_foldseek.sbatch) and the CALL (assign_structure_calls.sbatch).
#   RESCUE_CONFIG=<cfg> RESCUE_CHR=<N> [RESCUE_FOLD_RETRY=k] [RESCUE_FOLD_EXCLUDE=host1,host2] [RESCUE_DRYRUN=1] bash scripts/refold_missing.sh "<reason>"
# A fold array can lose tasks (broken GPU, node failure, time limit). run_foldseek.sbatch calls this helper when the models do not reconcile
# (bounded by RESCUE_FOLD_RETRY_MAX); `runRescuePanel.sh refold` calls it by hand. The fold itself (run_alphafold.sbatch), the GPU partition and
# constraint (rescue.config), the chunking (msa_chunks/chunk_i is reused, so chunk i holds the same a3m) and the concurrency
# (RESCUE_FOLD_MAX_CONCURRENT) are unchanged; only the array index list differs: the chunks whose n(rank_001) != n(a3m). An incomplete chunk
# dir is moved aside (fold_chunks_incomplete/) so the refold writes a fresh dir, like every other chunk. Nodes with a recorded broken GPU
# (logs/badgpu/*.tsv, written by run_alphafold.sbatch) and RESCUE_FOLD_EXCLUDE are excluded. It refuses while a fold job of this chromosome is still
# queued (two jobs must never write the same chunk dir). RESCUE_DRYRUN=1 lists what would be refolded, moves nothing and submits nothing.
# Inputs : results/chr<N>/structure/{msa_chunks/, fold_chunks/, logs/badgpu/}
# Outputs: the fold array -> foldrec -> call chain; one REFOLD line in logs/_jobids.txt and one line in logs/PROGRESS.md.
# Exit   : 0 a refold chain was submitted (dry run: incomplete chunks listed); 1 nothing to refold or refused (the caller then writes the STOP line).
set -eo pipefail
source "${RESCUE_CONFIG:?}"
WHY=${1:-manual}
cd "$RESCUE_LANE"
W="$RESCUE_RESULTS/structure"; CH="chr${RESCUE_CHR}"
[ -d "$W/msa_chunks" ] || { echo "[refold_missing:$CH] no msa_chunks/ -- the MSA step has not chunked this chromosome"; exit 1; }
# two jobs must never write the same chunk dir: refuse while a fold job of THIS chromosome is still queued
QF=$(squeue -h -u "$USER" -n rescue_fold -O 'JobID:30,StdOut:400' 2>/dev/null | grep -F -- "$W/logs/" || true)
[ -z "$QF" ] || { echo "[refold_missing:$CH] fold jobs of this chromosome are still queued -- refusing:"; echo "$QF" | cut -c1-120; exit 1; }
MISS=()
for d in "$W"/msa_chunks/chunk_*; do
  i=${d##*chunk_}
  na=$(find "$d/" -maxdepth 1 -name '*.a3m' | wc -l)
  np=0; [ -d "$W/fold_chunks/chunk_$i" ] && np=$(find "$W/fold_chunks/chunk_$i/" -maxdepth 1 -name '*_unrelaxed_rank_001_*.pdb' | wc -l)
  [ "$na" -eq "$np" ] && continue
  MISS+=("$i")
  if [ -d "$W/fold_chunks/chunk_$i" ] && [ "${RESCUE_DRYRUN:-0}" != 1 ]; then
    mkdir -p "$W/fold_chunks_incomplete"
    mv "$W/fold_chunks/chunk_$i" "$W/fold_chunks_incomplete/chunk_${i}_$(date +%Y%m%dT%H%M%S)"
    echo "[refold_missing:$CH] chunk_$i was incomplete ($np/$na models) -- moved aside, refold starts from a fresh dir"
  fi
done
[ "${#MISS[@]}" -gt 0 ] || { echo "[refold_missing:$CH] every chunk is complete -- nothing to refold"; exit 1; }
LIST=$(printf '%s\n' "${MISS[@]}" | sort -n | paste -sd,)
# models of chunks moved aside must leave the collected fold/ dir too (run_foldseek.sbatch re-links what exists)
[ "${RESCUE_DRYRUN:-0}" = 1 ] || find "$W/fold" -maxdepth 1 -xtype l -delete 2>/dev/null || true
EXC="${RESCUE_FOLD_EXCLUDE:-}"
if [ -d "$W/logs/badgpu" ]; then
  B=$(cut -f1 "$W"/logs/badgpu/*.tsv 2>/dev/null | sort -u | paste -sd, || true)
  [ -n "$B" ] && EXC="${EXC:+$EXC,}$B"
fi
XOPT=(); [ -n "$EXC" ] && XOPT=(--exclude="$EXC")
if [ "${RESCUE_DRYRUN:-0}" = 1 ]; then echo "[refold_missing:$CH] DRY RUN: would refold ${#MISS[@]} chunk(s) [$LIST], exclude=${EXC:-none}"; exit 0; fi
K="${RESCUE_FOLD_MAX_CONCURRENT:-4}"
EXP="ALL,RESCUE_CONFIG=$RESCUE_CONFIG,RESCUE_CHR=$RESCUE_CHR,RESCUE_FOLD_RETRY=${RESCUE_FOLD_RETRY:-0}"
JF=$(sbatch --parsable --array="${LIST}%${K}" --partition="$RESCUE_GPU_PARTITION" ${RESCUE_GPU_CONSTRAINT:+--constraint="$RESCUE_GPU_CONSTRAINT"} "${XOPT[@]}" \
       --export="$EXP" -o "$W/logs/fold_%A_%a.log" scripts/run_alphafold.sbatch)
JR=$(sbatch --parsable --dependency=afterany:$JF --export="$EXP" -o "$W/logs/foldrec_%j.log" scripts/run_foldseek.sbatch)
JK=$(sbatch --parsable --dependency=afterok:$JR  --export="$EXP" -o "$W/logs/call_%j.log" scripts/assign_structure_calls.sbatch)
# the keys FOLD_ARRAY / FOLDSEEK / CALL are the ones run_msa.sbatch writes; the report reads the last job of each step
echo "$CH REFOLD chunks=$LIST FOLD_ARRAY=$JF(%${K}) FOLDSEEK=$JR CALL=$JK exclude=${EXC:-none} retry=${RESCUE_FOLD_RETRY:-0} date=$(date -Is)" | tee -a logs/_jobids.txt
echo "- $(date -Is) $CH FOLD REFOLD of ${#MISS[@]} incomplete chunk(s) [$LIST] ($WHY): array $JF -> FOLDSEEK $JR -> CALL $JK; excluded nodes: ${EXC:-none}" >> logs/PROGRESS.md
