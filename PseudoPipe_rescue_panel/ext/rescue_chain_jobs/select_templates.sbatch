#!/usr/bin/env bash
#SBATCH --job-name=rescue_select
#SBATCH --partition=day
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=4G
# select_templates.sbatch -- template selection for the low-identity loci of one chromosome (CPU array task i = chromosome
# RESCUE_CHROMOSOMES[i]): the six select_templates.py steps candidates -> blast-source -> homology -> genewise -> select -> cap-binding,
# every parameter read from the frozen selector configuration (RESCUE_SELECTOR_CONFIG in rescue.config).
# Invocation (bin/runRescuePanel.sh chain does this):
#   sbatch --array=0 --export=ALL,RESCUE_CONFIG=<lane>/rescue.config,RESCUE_CHR=<N> -o logs/select_chr<N>_%A_%a.log select_templates.sbatch
# Inputs : results/chr<N>/selector_inputs_<N>.tsv (+ the MMseqs2 and TBLASTN hit tables, proteome and genome named in rescue.config and the
#          scope.config it sources); WISECONFIGDIR (config/cluster.env via bin/env.sh, carried into the job by --export=ALL).
# Outputs: results/chr<N>/selector/results/ (candidates, mm+blast, homology, genewise + .pep.fa, selection, cap-binding); one line in logs/PROGRESS.md.
# Exit   : 0 done; 1 when RESCUE_CHROMOSOMES is empty, the array index is beyond it, the frozen pad is not 2000, or a step fails.
set -eo pipefail
source "${RESCUE_CONFIG:?export RESCUE_CONFIG=<lane>/rescue.config}"
cd "$RESCUE_LANE"
SEL="python3 $RESCUE_SCRIPTS/select_templates.py"
set +u; [ -n "${PPR_ENV_SETUP:-}" ] && source "$PPR_ENV_SETUP"; module load miniconda >/dev/null 2>&1 || true; conda activate "$CONDA_ENV"   # conda activate is not set -u clean
export WISECONFIGDIR="${WISECONFIGDIR:?WISECONFIGDIR unset -- source bin/env.sh (config/cluster.env)}"
export TMPDIR="/tmp/rescue_select_${SLURM_JOB_ID:-$$}"; mkdir -p "$TMPDIR"
W="${SLURM_CPUS_PER_TASK:-4}"
IDX="${SLURM_ARRAY_TASK_ID:-0}"
read -r -a CH <<< "$RESCUE_CHROMOSOMES"
N=${#CH[@]}
[ "$N" -ge 1 ] || { echo '[select_templates] empty RESCUE_CHROMOSOMES'; exit 1; }
[ "$IDX" -lt "$N" ] || { echo "[select_templates] array index $IDX beyond RESCUE_CHROMOSOMES ($N)"; exit 1; }
TIER=M; PAD=2000
CHROMS="${CH[$IDX]}"; TAG="chr${CHROMS}"
export RESCUE_INPUTS="$RESCUE_RESULTS/selector_inputs_${CHROMS}.tsv"
export RESCUE_SELECTOR_OUT="$RESCUE_RESULTS/selector"
OUT="$RESCUE_SELECTOR_OUT"; mkdir -p "$OUT/results"
echo "[select_templates] job=${SLURM_JOB_ID:-none} task=$IDX host=$(hostname) cpus=$W chroms='$CHROMS' tag=$TAG tier=$TIER inputs=$RESCUE_INPUTS out=$OUT start=$(date -Is)"
CFG="$RESCUE_SELECTOR_CONFIG"
cfg() { python3 -c "import json,sys; c=json.load(open('$CFG')); print(c$1)"; }
GAP=$(cfg "['locus_definition']['merge_gap']"); SPAN=$(cfg "['locus_definition']['locus_span']")
FLANK=$(cfg "['candidate_generation']['flank']"); TOPN=$(cfg "['candidate_generation']['topn']")
TOPNB=$(cfg "['second_seed_source']['topn_blast']"); MAXW=$(cfg "['genewise']['max_window_bp']")
TIMEOUT=$(cfg "['genewise']['timeout_s']"); FAME=$(cfg "['homology']['fam_evalue']")
RATIO=$(cfg "['selection']['fam_override_ratio']"); MARGIN=$(cfg "['selection']['margin']")
CPAD=$(cfg "['genewise']['pad']"); [ "$CPAD" = "$PAD" ] || { echo "[select_templates] frozen pad $CPAD != $PAD"; exit 1; }
echo "[select_templates] frozen ($CFG): span=$SPAN gap=$GAP flank=$FLANK topn=$TOPN topn_blast=$TOPNB max_window=$MAXW timeout=$TIMEOUT famE=$FAME R=$RATIO margin=$MARGIN pad=$PAD"
C0=$OUT/results/candidates_tier${TIER}_${TAG}_blind_g${GAP}.tsv
C1=$OUT/results/candidates_tier${TIER}_${TAG}_blind_g${GAP}_mm+blast.tsv
HT=${TIER}_${TAG}_b${GAP}
T0=$(date +%s)
echo "[select_templates] $(date +%H:%M:%S) step 1/6 candidates"
$SEL candidates --tier "$TIER" --chroms "$CHROMS" --flank "$FLANK" --topn "$TOPN" --locus-span "$SPAN" --merge-gap "$GAP" --out "$C0"
echo "[select_templates] $(date +%H:%M:%S) step 2/6 TBLASTN source"
BB=(); [ -n "${RESCUE_BLAST_BED:-}" ] && BB=(--blast-bed "$RESCUE_BLAST_BED")      # the TBLASTN hit table is a config key
$SEL blast-source --candidates "$C0" --flank "$FLANK" --topn-blast "$TOPNB" --out "$C1" "${BB[@]}"
echo "[select_templates] $(date +%H:%M:%S) step 3/6 homology"
$SEL homology --candidates "$C1" --tag "$HT" --workers "$W"
echo "[select_templates] $(date +%H:%M:%S) step 4/6 genewise pad=$PAD"
$SEL genewise --candidates "$C1" --window fixed --pad "$PAD" --max-window "$MAXW" --timeout "$TIMEOUT" --tag "${HT}_pad${PAD}" --workers "$W"
echo "[select_templates] $(date +%H:%M:%S) step 5/6 select"
$SEL select --genewise "$OUT/results/genewise_${HT}_pad${PAD}.tsv" --tag "PRIMARY_${TIER}_${TAG}_pad${PAD}" \
    --homology "$OUT/results/homology_${HT}.tsv" --margins "$MARGIN" --fam-evalue "$FAME" --fam-override-ratio "$RATIO"
echo "[select_templates] $(date +%H:%M:%S) step 6/6 cap binding"
$SEL cap-binding --candidates "$C1" --pad "$PAD" --max-window "$MAXW" --out "$OUT/results/cap_binding_loci_${HT}.txt"
rm -rf "$TMPDIR"
echo "[select_templates] DONE job=${SLURM_JOB_ID:-none} task=$IDX tag=$TAG wall_s=$(( $(date +%s) - T0 )) end=$(date -Is)"
echo "- $(date -Is) chr${RESCUE_CHR} selector task $IDX ($TAG) done (job ${SLURM_JOB_ID:-none}, wall_s=$(( $(date +%s) - T0 )))" >> logs/PROGRESS.md
