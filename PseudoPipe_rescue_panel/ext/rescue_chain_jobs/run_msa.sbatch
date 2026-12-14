#!/usr/bin/env bash
#SBATCH --job-name=rescue_msa
#SBATCH --partition=day
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --signal=B:USR1@900
# run_msa.sbatch -- MSA: fetch one MSA per peptide of a chromosome from the remote ColabFold MMseqs2 server, then submit the rest
# of the chromosome's chain: run_alphafold.sbatch (GPU array over a3m chunks) -> run_foldseek.sbatch (Foldseek) -> assign_structure_calls.sbatch (CALL + report).
#
# How it works:
#   - a chromosome without peptides writes an EMPTY line to logs/_jobids.txt, runs report_chromosome.sh EMPTY and exits 0;
#   - a3m files already in msa/ (a resumed job) are kept when they belong to a fasta record; any other a3m is refused;
#   - msa_resume_loop.sh fetches the outstanding MSAs in rounds; around it, up to 20 attempts with 600 s pauses, and a stall
#     watchdog that kills a ColabFold client that has written no a3m for RESCUE_MSA_STALL_S seconds (default 1800); the next
#     round re-fetches whatever is still missing;
#   - 15 min before the 24 h limit (SIGUSR1) an incomplete job resubmits itself ONCE (same job name, singleton) unless
#     msa_chunks already exists; otherwise it writes a STOP line;
#   - when every record has its a3m and no stale a3m exists, msa/*.a3m are linked into msa_chunks/chunk_<i> (RESCUE_FOLD_CHUNK
#     per chunk) and the three jobs are submitted: run_alphafold.sbatch as an array 0-<last>%RESCUE_FOLD_MAX_CONCURRENT on
#     RESCUE_GPU_PARTITION (RESCUE_GPU_CONSTRAINT when set), run_foldseek.sbatch afterany the array, assign_structure_calls.sbatch afterok the Foldseek job.
# Invocation (by filter_peptides_for_folding.sbatch):
#   sbatch --job-name=rescue_msa --dependency=singleton --export=ALL,RESCUE_CONFIG=<lane>/rescue.config,RESCUE_CHR=<N> \
#          -o logs/msa_chr<N>_%j.log scripts/run_msa.sbatch
# Inputs : results/chr<N>/structure/pep/peptides_fold.fa (one record per distinct peptide; the record id is the ColabFold jobname)
# Outputs: structure/msa/<jobname>.a3m, structure/msa_chunks/chunk_<i>/ (symlinks), structure/fold_chunks/ (created for the
#          array), structure/logs/msa.log (the resume loop's log), lines in logs/_jobids.txt and logs/PROGRESS.md
# Exit   : 0 when the chain is submitted (or the chromosome has no peptides); 1 when a stale a3m is found, when msa_chunks already
#          exists, or when the MSAs are still incomplete after 20 attempts (a STOP line in PROGRESS.md).
set -eo pipefail
source "${RESCUE_CONFIG:?}"
cd "$RESCUE_LANE"
W="$RESCUE_RESULTS/structure"
FA="$W/pep/peptides_fold.fa"
CH="chr${RESCUE_CHR}"
mkdir -p "$W/msa" "$W/logs"
set +u; [ -n "${PPR_ENV_SETUP:-}" ] && source "$PPR_ENV_SETUP"; module load miniconda >/dev/null 2>&1 || true; conda activate "$CONDA_ENV"
NEXP=$(grep -c '^>' "$FA" || true)
echo "[msa:$CH] job=$SLURM_JOB_ID host=$(hostname) fasta=$FA records=$NEXP start=$(date -Is)"
echo "- $(date -Is) $CH MSA started (job $SLURM_JOB_ID, $NEXP peptides)" >> logs/PROGRESS.md
if [ "$NEXP" -eq 0 ]; then
  echo "[msa:$CH] nothing to fold on this chromosome"; echo "$CH MSA=$SLURM_JOB_ID EMPTY" >> logs/_jobids.txt
  [ -x "$RESCUE_SCRIPTS/report_chromosome.sh" ] && bash "$RESCUE_SCRIPTS/report_chromosome.sh" EMPTY || true
  exit 0
fi
# a3m already on disk belong to a resumed job (the jobname carries the peptide's sha1, so such an a3m is the right MSA for
# that peptide); an a3m that belongs to no fasta record is refused
python3 - "$W/msa" "$FA" <<'PY'
import os, sys
msa = sys.argv[1]
have = {f[:-4] for f in os.listdir(msa) if f.endswith(".a3m")}
keys = {l[1:].split()[0] for l in open(sys.argv[2]) if l.startswith(">")}
extra = have - keys
if extra:
    sys.exit(f"[msa] a3m not in this chromosome's fasta ({sorted(extra)[:5]}) -- refusing (fresh dirs only)")
print(f"[msa] pre-loop a3m {len(have)}/{len(keys)} (resumed {len(have)}); the server is contacted for the rest only")
PY
# resubmit-on-TIMEOUT: SIGUSR1 arrives 15 min before the time limit
on_usr1 () {
  HAVE=$(find "$W/msa" -maxdepth 1 -name '*.a3m' | wc -l)
  if [ "$HAVE" -lt "$NEXP" ] && [ ! -e "$W/msa_chunks" ] && [ ! -f "$W/logs/.msa_resubmitted" ]; then
    touch "$W/logs/.msa_resubmitted"
    R=$(sbatch --parsable --job-name="$SLURM_JOB_NAME" --dependency=singleton --export="ALL,RESCUE_CONFIG=$RESCUE_CONFIG,RESCUE_CHR=$RESCUE_CHR" -o "logs/msa_${CH}_%j.log" scripts/run_msa.sbatch)
    echo "$CH MSA_RESUBMIT=$R after TIMEOUT of $SLURM_JOB_ID ($HAVE/$NEXP a3m) date=$(date -Is)" >> logs/_jobids.txt
    echo "- $(date -Is) $CH MSA job $SLURM_JOB_ID near its 24 h limit with $HAVE/$NEXP a3m -> resubmitted ONCE as $R (singleton; resumes from the a3m on disk)" >> logs/PROGRESS.md
  elif [ "$HAVE" -lt "$NEXP" ]; then
    echo "- $(date -Is) **STOP** $CH MSA job $SLURM_JOB_ID near its limit with $HAVE/$NEXP a3m and no automatic resubmit (msa_chunks exists or already resubmitted once) -- manual: rm msa_chunks if no fold array was submitted, then resubmit run_msa.sbatch" >> logs/PROGRESS.md
  fi
}
trap on_usr1 USR1
# stall watchdog: while a round runs, no new a3m for STALL_S seconds -> this chromosome's hung ColabFold client is killed and the
# resume loop re-fetches the outstanding set from the a3m on disk
STALL_S=${RESCUE_MSA_STALL_S:-1800}
newest_a3m_age () { local n; n=$(find "$W/msa" -maxdepth 1 -name '*.a3m' -printf '%T@\n' 2>/dev/null | sort -n | tail -1); [ -n "$n" ] && echo $(( $(date +%s) - ${n%.*} )) || echo $(( $(date +%s) - T_ROUND )); }
waitpid () {           # re-wait after a trapped USR1 (never two loops at once) + the stall watchdog
  T_ROUND=$(date +%s)
  while kill -0 "$1" 2>/dev/null; do
    sleep 60 & wait $! || true
    kill -0 "$1" 2>/dev/null || break
    if [ "$(newest_a3m_age)" -gt "$STALL_S" ] && [ $(( $(date +%s) - T_ROUND )) -gt "$STALL_S" ]; then
      echo "[msa:$CH] $(date -Is) STALL: no new a3m for > $STALL_S s -- killing the hung colabfold client (the resume loop re-fetches the outstanding set)" | tee -a "$W/logs/msa.log"
      echo "- $(date -Is) $CH MSA stall watchdog: no new a3m for > $STALL_S s, hung ColabFold client killed, resume loop continues (job $SLURM_JOB_ID)" >> logs/PROGRESS.md
      pkill -f "colabfold.batch --msa-only.*$W/msa" || true
      T_ROUND=$(date +%s)
    fi
  done
  wait "$1" 2>/dev/null || true
}
# up to 20 attempts of the resume loop (20 rounds each), 600 s between attempts
OK=0
for attempt in $(seq 1 20); do
  bash "$RESCUE_SCRIPTS/msa_resume_loop.sh" "$FA" "$W/msa" 20 >> "$W/logs/msa.log" 2>&1 &
  waitpid $!
  HAVE=$(find "$W/msa" -maxdepth 1 -name '*.a3m' | wc -l)
  grep -E 'round|FINAL' "$W/logs/msa.log" | tail -3
  if [ "$HAVE" -ge "$NEXP" ]; then OK=1; break; fi
  echo "[msa:$CH] attempt $attempt incomplete ($HAVE/$NEXP a3m) -- server trouble? sleeping 600 s" | tee -a "$W/logs/msa.log"
  sleep 600 &
  waitpid $!
done
[ "$OK" -eq 1 ] || { echo "- $(date -Is) **STOP** $CH MSA INCOMPLETE after 20 attempts (MSA server blocks us?) job $SLURM_JOB_ID" >> logs/PROGRESS.md; exit 1; }
rm -f "$W/msa/_outstanding.fa"
python3 - "$FA" "$W/msa" <<'PY'
import os, sys
fa, msa = sys.argv[1:3]
keys = [l[1:].split()[0] for l in open(fa) if l.startswith(">")]
assert len(keys) == len(set(keys)), "duplicate fasta keys"
missing = [k for k in keys if not os.path.exists(f"{msa}/{k}.a3m")]
assert not missing, f"a3m missing for {missing}"
extra = [f for f in os.listdir(msa) if f.endswith(".a3m") and f[:-4] not in keys]
assert not extra, f"a3m files not in the fasta (stale?): {extra}"
print(f"[msa] {len(keys)} fasta records, all have an a3m, no stale a3m")
PY
# chunk the a3m for the GPU array (fresh directories only) and submit the rest of the chain
CHUNKS="$W/msa_chunks"; CS="${RESCUE_FOLD_CHUNK:-16}"; K="${RESCUE_FOLD_MAX_CONCURRENT:-4}"
[ -e "$CHUNKS" ] && { echo "[msa:$CH] $CHUNKS exists -- refusing to reuse (fresh dirs only)"; exit 1; }
mkdir -p "$CHUNKS" "$W/fold_chunks"
i=0
for f in $(find "$W/msa" -maxdepth 1 -name '*.a3m' | sort); do
  c=$(( i / CS )); mkdir -p "$CHUNKS/chunk_$c"; ln -s "$(readlink -f "$f")" "$CHUNKS/chunk_$c/"; i=$((i+1))
done
LAST=$(( (i + CS - 1) / CS - 1 ))
EXP="ALL,RESCUE_CONFIG=$RESCUE_CONFIG,RESCUE_CHR=$RESCUE_CHR"
JF=$(sbatch --parsable --array=0-${LAST}%${K} --partition="$RESCUE_GPU_PARTITION" ${RESCUE_GPU_CONSTRAINT:+--constraint="$RESCUE_GPU_CONSTRAINT"} \
       --export="$EXP" -o "$W/logs/fold_%A_%a.log" scripts/run_alphafold.sbatch)
JR=$(sbatch --parsable --dependency=afterany:$JF --export="$EXP" -o "$W/logs/foldrec_%j.log" scripts/run_foldseek.sbatch)
JK=$(sbatch --parsable --dependency=afterok:$JR  --export="$EXP" -o "$W/logs/call_%j.log" scripts/assign_structure_calls.sbatch)
echo "$CH MSA=$SLURM_JOB_ID FOLD_ARRAY=$JF(0-${LAST}%${K},chunk=$CS) FOLDSEEK=$JR CALL=$JK fasta_records=$NEXP a3m=$i date=$(date -Is)" | tee -a logs/_jobids.txt
echo "- $(date -Is) $CH MSA complete ($i a3m); FOLD array $JF (0-${LAST}%${K}) -> FOLDSEEK $JR -> CALL $JK" >> logs/PROGRESS.md
