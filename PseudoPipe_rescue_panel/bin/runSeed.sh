#!/usr/bin/env bash
# Step 5 -- the MMseqs2 seed search (one array task per chromosome) and PseudoPipe stages 0-6 with the
# protein_coding-only exon mask, chained afterok. Output: <run folder>/output/seed/output/chr<N>/chr<N>.mmseqs2.hits.tsv
# and <run folder>/output/seed/downstream/evalue_1e-04_recovered/pgenes/{plus,minus}/gff/extended/<N>.extended.{gff,fa}.
#   runSeed.sh (--chr "21 X" | --all) [--mem 64G] [--time 6:00:00] [--cpus 8] [--stages-time 02:00:00]
# --mem/--time/--cpus size the seed-search tasks; --stages-time is the time limit of the stages 0-6 job.
# chr21: ~28 min on 8 CPUs / ~32 GB; chr1-2: 2-3 h. Stages 0-6: minutes per chromosome.
set -eo pipefail
: "${Pseudopipe_rescue_HOME:?source bin/env.sh first}"; : "${Pseudopipe_rescue_SEED_OUT:?}"
CHRS=""; MEM=64G; TIME=6:00:00; CPUS=8; STIME=02:00:00
while [ $# -gt 0 ]; do case "$1" in
  --chr) CHRS="$2"; shift 2;; --all) CHRS="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y"; shift;;
  --mem) MEM=$2; shift 2;; --time) TIME=$2; shift 2;; --cpus) CPUS=$2; shift 2;; --stages-time) STIME=$2; shift 2;;
  *) echo "[seed] unknown option $1" >&2; exit 2;; esac; done
[ -n "$CHRS" ] || { echo "[seed] give --chr \"21\" or --all" >&2; exit 2; }
ALL=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y); IDX=""
for c in $CHRS; do i=-1; for k in "${!ALL[@]}"; do [ "${ALL[$k]}" = "$c" ] && i=$k; done; [ "$i" -ge 0 ] || { echo "[seed] unknown chromosome $c" >&2; exit 2; }; IDX="${IDX:+$IDX,}$i"; done
cd "$Pseudopipe_rescue_SEED_OUT"; mkdir -p logs output downstream
: "${CPU_PARTITION:?not set -- edit config/cluster.env and re-source bin/env.sh (README Step 1) before submitting jobs}"
JM=$(sbatch --parsable --array="$IDX" --cpus-per-task="$CPUS" --mem="$MEM" --time="$TIME" --export=ALL \
     -o logs/mmseqs2_%A_%a.out -e logs/mmseqs2_%A_%a.err "$Pseudopipe_rescue_HOME/ext/sequence_stage_jobs/seed_search.sbatch")
echo "[seed] Submitted batch job $JM (seed search array, tasks $IDX = chr $CHRS)"
JR=$(sbatch --parsable --dependency=afterok:"$JM" --time="$STIME" --export=ALL,CHRS="$CHRS" \
     -o logs/%x_%j.out -e logs/%x_%j.err "$Pseudopipe_rescue_HOME/ext/sequence_stage_jobs/stages_0_6.sbatch")
echo "[seed] Submitted batch job $JR (stages 0-6, afterok $JM)"
echo "SEED SEED_SEARCH_ARRAY=$JM STAGES_0_6=$JR chrs='$CHRS' submitted=$(date -Is)" >> logs/_jobids.txt
echo "[seed] when both finish: $Pseudopipe_rescue_SEED_OUT/downstream/evalue_1e-04_recovered/summary.json lists the chromosomes; then runTfasty.sh --chr \"$CHRS\" --after $JR"
