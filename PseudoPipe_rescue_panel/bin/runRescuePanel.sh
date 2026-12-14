#!/usr/bin/env bash
# Steps 7-8 -- the rescue panel: the lane (the rescue run's own folder), the front end and the per-chromosome chain.
#   runRescuePanel.sh init --chromosomes "21 X"   create <outputDir>/lane (configs rendered from config/*.template, the
#                                                 register, a copy of the scripts), then freeze the register (prepare_rescue_run.py register --freeze)
#   runRescuePanel.sh frontend [--sbatch]         the candidate pool and filters (run_frontend.sbatch) on the tfasty output (inline; seconds on chr21)
#   runRescuePanel.sh chain <CHR> [<CHR> ...]     per chromosome: prepare_rescue_run.py build-inputs + forecast + register --revise, the selector job
#                                                 (select_templates.sbatch, job rescue_select) and the peptide filter (filter_peptides_for_folding.sbatch,
#                                                 job rescue_filter), which submits MSA -> fold -> Foldseek -> CALL -> report
#   runRescuePanel.sh status                      PROGRESS.md tail + queued jobs
#   runRescuePanel.sh refold <CHR>                refold the incomplete fold chunks of a chromosome (refold_missing.sh)
# The lane holds its own copy of the scripts beside their config (lane/scripts/, lane/frontend/scripts/); every later launch
# re-verifies the frozen register (filter_peptides_for_folding.sbatch -> prepare_rescue_run.py register --verify).
set -eo pipefail
: "${PPR_HOME:?source bin/env.sh first}"; : "${PPR_LANE:?}"; : "${PPR_TFASTY_OUT:?}"
CMD=${1:-}; shift || true
live () { squeue -h -j "$1" -o %T 2>/dev/null | grep -q .; }
case "$CMD" in
init)
  CHROMS=""; while [ $# -gt 0 ]; do case "$1" in --chromosomes) CHROMS="$2"; shift 2;; *) echo "[init] unknown option $1" >&2; exit 2;; esac; done
  [ -n "$CHROMS" ] || { echo "[init] usage: runRescuePanel.sh init --chromosomes \"21\"" >&2; exit 2; }
  [ -e "$PPR_LANE/logs/register_md5.txt" ] && { echo "[init] $PPR_LANE is already frozen (logs/register_md5.txt). Use a new <outputDir> for a fresh lane." >&2; exit 1; }
  mkdir -p "$PPR_LANE"/{scripts/utils,frontend/scripts,frontend/ref,frontend/results,results/tfasty_check,logs}
  TODAY=$(date +%F)
  sed -e "s|@CHROMOSOMES@|$CHROMS|g" -e "s|@DATE@|$TODAY|g" "$PPR_HOME/config/scope.config.template" > "$PPR_LANE/scope.config"
  sed -e "s|@DATE@|$TODAY|g" -e "s|^source \${PPR_LANE}/scope.config|source $PPR_LANE/scope.config|" "$PPR_HOME/config/rescue.config.template" > "$PPR_LANE/rescue.config"
  cp "$PPR_HOME/config/SETTINGS_REGISTER.template.md" "$PPR_LANE/SETTINGS_REGISTER.md"
  cp "$PPR_HOME"/core/rescue_evaluation/*.py "$PPR_LANE/scripts/"                 # prepare_rescue_run.py select_templates.py filter_peptides_for_folding.py assign_structure_calls.py report.py foldrec.py
  cp "$PPR_HOME"/core/rescue_evaluation/utils/*.py "$PPR_LANE/scripts/utils/"
  find "$PPR_HOME/ext/rescue_chain_jobs" -maxdepth 1 -type f -exec cp {} "$PPR_LANE/scripts/" \;            # the chain job scripts
  find "$PPR_HOME/core/candidate_filtering" -maxdepth 1 -type f -exec cp {} "$PPR_LANE/frontend/scripts/" \;   # the front end
  chmod +x "$PPR_LANE"/scripts/*.sh "$PPR_LANE"/scripts/*.sbatch "$PPR_LANE"/frontend/scripts/*.sh "$PPR_LANE"/frontend/scripts/*.sbatch
  [ -s "$PPR_DATA/data/example_chr21/cds_protein_coding_chr21.bed" ] && cp -n "$PPR_DATA/data/example_chr21/cds_protein_coding_chr21.bed" "$PPR_LANE/frontend/ref/" || true
  (cd "$PPR_LANE" && find scripts frontend/scripts -type f | sort | xargs md5sum > SCRIPTS_MD5.txt)
  (cd "$PPR_LANE" && md5sum scope.config "$PPR_HOME/config/selector_config.json" "$PPR_HOME/core/rescue_evaluation/foldrec.py" > CONFIG_MD5.txt)   # what the register does not freeze; chain re-verifies it
  { echo "recorded $(date -Is) by runRescuePanel.sh init"; for t in mmseqs foldseek bedtools samtools genewise tfasty36 ssearch36 python3; do printf "%s\t%s\n" "$t" "$(command -v $t || echo MISSING)"; done
    mmseqs version 2>/dev/null | sed "s/^/mmseqs_version\t/"; foldseek version 2>/dev/null | sed "s/^/foldseek_version\t/"; bedtools --version 2>/dev/null | sed "s/^/bedtools\t/"; samtools --version 2>/dev/null | head -1 | sed "s/^/samtools\t/"
    for v in "$PPR_FOLDSEEK_DBS"/*.version; do [ -f "$v" ] && printf "%s\t%s\n" "$(basename "$v")" "$(tr "\n" " " < "$v")"; done
    for f in "$PPR_DATA/data/reference/rmsk/rmsk.txt.gz" "$PPR_DATA/data/reference/rmsk/rmsk.hg38.genome.bed" "$PPR_DATA/data/pseudopipe_output/ppipe_exons_hits.bed" "$PPR_DATA/data/pseudopipe_output/YJ/Homo_sapiens.GRCh38.pgene.txt"; do [ -f "$f" ] && md5sum "$f"; done
    echo "COLABFOLD_PY\t${COLABFOLD_PY:-unset}"; } > "$PPR_LANE/TOOL_VERSIONS.txt" 2>/dev/null || true
  echo "[init] lane $PPR_LANE: $(wc -l < "$PPR_LANE/SCRIPTS_MD5.txt") scripts copied (SCRIPTS_MD5.txt); chromosomes: $CHROMS"
  export RESCUE_CHR=${CHROMS%% *}
  python3 "$PPR_LANE/scripts/prepare_rescue_run.py" register --freeze
  echo "[init] register frozen: $PPR_LANE/logs/register_md5.txt"
  python3 "$PPR_LANE/scripts/prepare_rescue_run.py" config --check | grep -E '^\[(scope|rescue)\] |\[(MISSING|FORBIDDEN)\]' || echo "[init] (config --check lists MISSING items until runSeed/runTfasty/frontend have produced them)"
  ;;
frontend)
  SB=0; [ "${1:-}" = "--sbatch" ] && SB=1
  export TAG=run TFASTY_ROOT="$PPR_TFASTY_OUT" PPR_FE="$PPR_LANE/frontend"
  n=$(ls "$PPR_TFASTY_OUT"/chr*/pgenes/*/pgenes/*.sptrembl.all.gff 2>/dev/null | wc -l)
  [ "$n" -gt 0 ] || { echo "[frontend] no stage-14 GFF under $PPR_TFASTY_OUT/chr*/pgenes/*/pgenes/ -- run runTfasty.sh first" >&2; exit 1; }
  cd "$PPR_LANE"
  if [ "$SB" = 1 ]; then
    : "${PPR_CPU_PARTITION:?not set -- edit config/cluster.env and re-source bin/env.sh (README Step 3) before submitting jobs}"
    J=$(sbatch --parsable --export=ALL -o "logs/frontend_%j.log" frontend/scripts/run_frontend.sbatch); echo "[frontend] Submitted batch job $J"; echo "FRONTEND job=$J submitted=$(date -Is)" >> logs/_jobids.txt
  else
    bash frontend/scripts/run_frontend.sbatch 2>&1 | tee "logs/frontend_$(date +%Y%m%d_%H%M%S).log"
    echo "[frontend] frontend_pass.tsv: $(awk 'NR>1' frontend/results/frontend_pass.tsv | wc -l) rows; poolD.tsv: $(awk 'NR>1' frontend/results/poolD.tsv | wc -l) rows"
  fi
  ;;
chain)
  [ $# -ge 1 ] || { echo "[chain] usage: runRescuePanel.sh chain <CHR> [<CHR> ...]" >&2; exit 2; }
  cd "$PPR_LANE"; [ -s frontend/results/poolD.tsv ] || { echo "[chain] front end missing (runRescuePanel.sh frontend)" >&2; exit 1; }
  : "${PPR_CPU_PARTITION:?not set -- edit config/cluster.env and re-source bin/env.sh (README Step 3) before submitting jobs}"
  md5sum -c --quiet CONFIG_MD5.txt || { echo "[chain] CONFIG_MD5.txt mismatch: scope.config, the selector JSON or foldrec.py changed since init -- re-init a fresh lane" >&2; exit 1; }
  EMPTY=""
  PREVF=$(grep -E '^chr[^ ]+ SELECT_ARRAY=' logs/_jobids.txt 2>/dev/null | tail -1 | sed -E 's/.*FILTER=([0-9]+).*/\1/' || true)
  for c in "$@"; do
    export RESCUE_CHR=$c
    python3 scripts/prepare_rescue_run.py build-inputs 2>&1 | tee "logs/build_inputs_chr${c}.log" | grep -E '^\[build-inputs\]' || true
    if [ "$(awk 'NR>1' "results/chr$c/selector_inputs_$c.tsv" 2>/dev/null | wc -l)" -eq 0 ]; then
      echo "- $(date -Is) **STOP** chr$c: no pool-D candidates on this chromosome (the front end passed zero rows) -- nothing to select or fold; an empty result, not a crash" >> logs/PROGRESS.md
      echo "[chain] chr$c: zero candidates (STOP line written to logs/PROGRESS.md); skipping it"; EMPTY="$EMPTY chr$c"; continue
    fi
    python3 scripts/prepare_rescue_run.py forecast --chr "$c" --write 2>&1 | tee "logs/forecast_chr${c}.log"
    K=$(ls -d logs/register_revisions/rev[0-9]* 2>/dev/null | sed 's/.*rev//' | grep -E '^[0-9]+$' | sort -n | tail -1); NEXT=$((K + 1))
    UM=$(md5sum frontend/results/poolD.tsv | cut -d' ' -f1)
    echo "- **Revision ${NEXT}** ($(date -Is), runRescuePanel.sh chain): forecast keys appended to \`rescue.config\` by \`prepare_rescue_run.py forecast\` for chr ${c} (rule round(199/451 x n) / round(136/451 x n)); universe = front end build run (poolD.tsv md5 ${UM}). No scientific knob changed." >> SETTINGS_REGISTER.md
    python3 scripts/prepare_rescue_run.py register --revise "revision ${NEXT}: forecast keys chr ${c}" | tail -2
    python3 scripts/prepare_rescue_run.py register --verify
    ARR=0
    E="ALL,RESCUE_CONFIG=$RESCUE_CONFIG,RESCUE_CHR=$c"
    JS=$(sbatch --parsable --array="$ARR" --export="$E" -o "logs/select_chr${c}_%A_%a.log" scripts/select_templates.sbatch)
    D="afterok:$JS"; if [ -n "$PREVF" ] && live "$PREVF"; then D="$D,afterany:$PREVF"; fi; D="$D,singleton"
    JF=$(sbatch --parsable --dependency="$D" --export="$E" -o "logs/filter_chr${c}_%j.log" scripts/filter_peptides_for_folding.sbatch)
    echo "chr$c SELECT_ARRAY=$JS tasks=$ARR FILTER=$JF dependency=$D submitted=$(date -Is)" | tee -a logs/_jobids.txt
    echo "- $(date -Is) chr$c chain submitted: selector array $JS -> peptide filter $JF (dependency $D); from the peptide filter on, the chain submits its own steps (MSA -> fold -> Foldseek -> CALL -> report)" >> logs/PROGRESS.md
    PREVF=$JF
  done
  echo "[chain] follow with: runRescuePanel.sh status"
  [ -z "$EMPTY" ] || { echo "[chain] chromosomes with no candidates:$EMPTY (see logs/PROGRESS.md)"; exit 3; }
  ;;
status)
  echo "== $PPR_LANE/logs/PROGRESS.md (tail)"; tail -n 25 "$PPR_LANE/logs/PROGRESS.md" 2>/dev/null || echo "(no PROGRESS.md yet)"
  echo "== queued/running jobs"; squeue -u "$USER" -o "%.10i %.16j %.9T %.10M %.12P %R" 2>/dev/null | grep -E 'JOBID|rescue_|tfasty_chr|stages_0_6|seed_search|frontend' || echo "(none)"
  ;;
refold)
  c=${1:?runRescuePanel.sh refold <CHR>}; export RESCUE_CHR=$c; cd "$PPR_LANE"
  bash scripts/refold_missing.sh "manual refold (runRescuePanel.sh refold chr$c)"
  ;;
*) sed -n '2,12p' "$0"; exit 2;;
esac
