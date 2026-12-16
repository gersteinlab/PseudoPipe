#!/usr/bin/env bash
#SBATCH --job-name=frontend
#SBATCH --partition=day
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
# The front end (README Step 7): the candidate pool from the stage-14 GFFs of every chromosome under TFASTY_ROOT, then the
# not-in-v1, RepeatMasker and protein-coding-CDS filters; pool D (identity < 0.70) is what the rescue chain reads.
#   TAG=run TFASTY_ROOT=<run folder>/output/tfasty Pseudopipe_rescue_FE=<run folder>/output/rescue/frontend   bash run_frontend.sbatch   (or sbatch; runRescuePanel.sh frontend sets these)
# Steps (scripts/ of the rescue folder's frontend/): build_candidate_pool.py build -> filter_candidates.sh corroborate ->
# build_candidate_pool.py assemble -> filter_candidates.sh rmsk -> filter -> poold. Every file goes to results/build_<TAG>/ first
# (candidates_raw.tsv, candidates.bed, flags_not_in_v1/, flags_all/, rescue_candidates.tsv, _repeat_coverage.tsv,
# frontend_pass.tsv, frontend_funnel.tsv, poolD.tsv, ...); the build is then published into results/ (*.tmp + mv, never
# while a rescue_filter / rescue_assign job of this user runs), md5s before/after go to results/UNIVERSE_MD5.txt and one line to <rescue folder>/logs/PROGRESS.md.
set -eo pipefail
: "${TAG:?TAG=run}"; : "${TFASTY_ROOT:?TFASTY_ROOT=<run folder>/output/tfasty}"; : "${Pseudopipe_rescue_FE:?Pseudopipe_rescue_FE=<run folder>/output/rescue/frontend}"
S=$Pseudopipe_rescue_FE/scripts; R=$Pseudopipe_rescue_FE/results; OUT=$R/build_$TAG
LANE=$(dirname "$Pseudopipe_rescue_FE")
mkdir -p "$OUT" "$R"
set +u; [ -n "${ENV_SETUP:-}" ] && source "$ENV_SETUP"; module load miniconda >/dev/null 2>&1 || true; conda activate "${CONDA_ENV:-pseudopipe_rescue}"; set -u
echo "[frontend] job=${SLURM_JOB_ID:-inline} host=$(hostname) tag=$TAG start=$(date -Is)"
T0=$(date +%s)
python3 "$S/build_candidate_pool.py" build --tfasty-root "$TFASTY_ROOT" --out-dir "$OUT";   echo "[frontend] pool done $(( $(date +%s) - T0 )) s"
bash "$S/filter_candidates.sh" corroborate "$OUT";                                          echo "[frontend] corroborate done $(( $(date +%s) - T0 )) s"
python3 "$S/build_candidate_pool.py" assemble --out-dir "$OUT";                             echo "[frontend] assemble done $(( $(date +%s) - T0 )) s"
bash "$S/filter_candidates.sh" rmsk "$OUT";                                                 echo "[frontend] rmsk done $(( $(date +%s) - T0 )) s"
bash "$S/filter_candidates.sh" filter "$OUT";                                               echo "[frontend] filter done $(( $(date +%s) - T0 )) s"
bash "$S/filter_candidates.sh" poold "$OUT";                                                echo "[frontend] poold done $(( $(date +%s) - T0 )) s"
# ---- publish (never while a rescue_filter / rescue_assign job runs: they read these tables)
while squeue -u "$USER" -h -o "%j" | grep -qE '^rescue_(evaluate|call)$'; do echo "[frontend] waiting: rescue_filter/rescue_assign running"; sleep 60; done
{ echo "# $(date -Is) BEFORE publish (build $TAG, job ${SLURM_JOB_ID:-inline})"; for f in frontend_pass.tsv poolD.tsv candidates_raw.tsv candidates.bed rescue_candidates.tsv; do [ -f "$R/$f" ] && md5sum "$R/$f"; done; } >> "$R/UNIVERSE_MD5.txt"
for f in candidates_raw.tsv candidates.bed candidates.sorted.bed not_in_v1.bed v1_calls.bed rescue_candidates.tsv _repeat_coverage.tsv frontend_pass.tsv frontend_funnel.tsv poolD.tsv; do
  cp "$OUT/$f" "$R/$f.tmp" && mv "$R/$f.tmp" "$R/$f"
done
rm -rf "$R/flags_not_in_v1" "$R/flags_all"; cp -r "$OUT/flags_not_in_v1" "$OUT/flags_all" "$R/"
{ echo "# $(date -Is) AFTER publish (build $TAG, job ${SLURM_JOB_ID:-inline})"; for f in frontend_pass.tsv poolD.tsv candidates_raw.tsv candidates.bed rescue_candidates.tsv; do md5sum "$R/$f"; done; } >> "$R/UNIVERSE_MD5.txt"
echo "[frontend] published build $TAG into $R (md5 in UNIVERSE_MD5.txt) end=$(date -Is) wall=$(( $(date +%s) - T0 )) s"
echo "- $(date -Is) front end build $TAG (job ${SLURM_JOB_ID:-inline}): filters passed, tables published: $(awk -F'\t' 'NR>1' "$R/frontend_pass.tsv" | wc -l) frontend_pass, $(awk -F'\t' 'NR>1' "$R/poolD.tsv" | wc -l) pool-D candidates" >> "$LANE/logs/PROGRESS.md"
