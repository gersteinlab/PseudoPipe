#!/usr/bin/env bash
# Step 6 -- PseudoPipe stages 7-14 (TFASTY re-alignment as a SLURM array, classification) per chromosome, with
# --skip-blast-score-filtering (marginal mode) and a loud merge (a missing chunk aborts). Output: <run folder>/output/tfasty/chr<N>/pgenes/{plus,minus}/
# pgenes/<N>.sptrembl.all.{gff,fa}, pipeline.log, run_metrics.txt.
#   runTfasty.sh --chr "21 X" | --all  [--after <jobid>] [--maxc 8] [--task-time 01:00:00] [--orch-time 04:00:00]
#   runTfasty.sh --check "21 X" | --check all    completeness per chromosome (every window aligned and merged; the report
#                                                goes to <run folder>/output/tfasty/checks/completeness_chr<N>.txt)
# One orchestrator job per chromosome (job tfasty_chr<N>; it polls its own arrays); at most --maxc chromosomes run at once.
set -eo pipefail
: "${Pseudopipe_rescue_HOME:?source bin/env.sh first}"; : "${Pseudopipe_rescue_TFASTY_OUT:?}"
ALLCHR="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y"
CHRS=""; CHECK=""; AFTER=""; MAXC=8; TASK_TIME=01:00:00; ORCH_TIME=04:00:00; 
while [ $# -gt 0 ]; do case "$1" in
  --chr) CHRS="$2"; shift 2;; --all) CHRS="$ALLCHR"; shift;; --check) CHECK="$2"; [ "$CHECK" = all ] && CHECK="$ALLCHR"; shift 2;; --after) AFTER=$2; shift 2;; --maxc) MAXC=$2; shift 2;;
  --task-time) TASK_TIME=$2; shift 2;; --orch-time) ORCH_TIME=$2; shift 2;; *) echo "[tfasty] unknown option $1" >&2; exit 2;; esac; done
if [ -n "$CHECK" ]; then
  FAIL=0
  for c in $CHECK; do echo "================ chr$c completeness"; bash "$Pseudopipe_rescue_HOME/ext/sequence_stage_jobs/check_tfasty_completeness.sh" "$c" "$Pseudopipe_rescue_TFASTY_OUT" || { echo "chr$c completeness FAIL"; FAIL=1; }; done
  [ $FAIL -eq 0 ] && echo "[tfasty] CHECK PASS" || { echo "[tfasty] CHECK FAIL"; exit 1; }
  exit 0
fi
[ -n "$CHRS" ] || { echo "[tfasty] give --chr \"21\", --all, or --check \"21\"" >&2; exit 2; }
: "${CPU_PARTITION:?not set -- edit config/cluster.env and re-source bin/env.sh (README Step 1) before submitting jobs}"
mkdir -p "$Pseudopipe_rescue_TFASTY_OUT/logs" "$Pseudopipe_rescue_TFASTY_OUT/launchers" "$Pseudopipe_rescue_TFASTY_OUT/_no_blast"
CHR_LIST="$CHRS" LAUNCHER_DIR="$Pseudopipe_rescue_TFASTY_OUT/launchers" ORCH_PARTITION="$SBATCH_PARTITION" ARRAY_PARTITION="$ARRAY_PARTITION" \
  TASK_TIME="$TASK_TIME" ORCH_TIME="$ORCH_TIME" bash "$Pseudopipe_rescue_HOME/ext/sequence_stage_jobs/write_tfasty_launcher.sh"
i=0; declare -a IDS
for c in $CHRS; do
  L="$Pseudopipe_rescue_TFASTY_OUT/launchers/submit_recovered_chr$c.sh"; [ -x "$L" ] || { echo "[tfasty] missing launcher $L" >&2; exit 1; }
  d=""; [ -n "$AFTER" ] && d="afterok:$AFTER"
  if [ "$i" -ge "$MAXC" ]; then d="${d:+$d,}afterany:${IDS[$((i-MAXC))]}"; fi
  id=$(sbatch --parsable ${d:+--dependency=$d} --export=ALL "$L")
  IDS+=("$id"); echo "[tfasty] Submitted batch job $id (chr$c orchestrator${d:+, dependency $d})"
  echo "TFASTY chr=$c ORCH=$id dependency='$d' submitted=$(date -Is)" >> "$Pseudopipe_rescue_TFASTY_OUT/logs/_jobids.txt"
  i=$((i+1))
done
echo "[tfasty] ${#IDS[@]} launcher(s) submitted; when done: runTfasty.sh --check \"$CHRS\""
