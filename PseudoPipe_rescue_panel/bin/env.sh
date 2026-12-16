#!/usr/bin/env bash
# Pseudopipe_rescue_panel -- environment (README Step 2). MUST be sourced, never executed:
#     source bin/env.sh <run folder>
#   <run folder>  everything one run reads and writes: input/ (Step 3 fills it), output/{seed,tfasty,rescue}/ and results/;
#                 created when missing (input/pseudopipe/, output/, results/); any absolute or relative path without spaces
# Every path the pipeline uses is derived from the run folder (made absolute here, because paths are written into launchers
# and configs as text) plus config/cluster.env. The configs ship as templates whose ${Pseudopipe_rescue_*} references both loaders
# (bash `source` and the rescue folder's scripts/utils/config.py) expand from this environment.
if [ "${BASH_SOURCE[0]:-}" = "$0" ]; then
  echo "[env] source this file, do not execute it:  source bin/env.sh <run folder>" >&2; exit 2
fi
if [ $# -ne 1 ]; then echo "[env] usage: source bin/env.sh <run folder>   (exactly one argument)" >&2; return 2; fi
export Pseudopipe_rescue_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
mkdir -p "$1/input/pseudopipe" "$1/output" "$1/results" || { echo "[env] cannot create the run folder $1" >&2; return 2; }
export Pseudopipe_rescue_RUN_ROOT="$(cd "$1" && pwd)"
export Pseudopipe_rescue_INPUTS="$Pseudopipe_rescue_RUN_ROOT/input"
export Pseudopipe_rescue_OUT="$Pseudopipe_rescue_RUN_ROOT/output"
export Pseudopipe_rescue_RESULTS="$Pseudopipe_rescue_RUN_ROOT/results"
export Pseudopipe_rescue_PANEL_OUT="$Pseudopipe_rescue_OUT/rescue"
export Pseudopipe_rescue_SEED_OUT="$Pseudopipe_rescue_OUT/seed"
export Pseudopipe_rescue_TFASTY_OUT="$Pseudopipe_rescue_OUT/tfasty"
export Pseudopipe_rescue_REF_DIR="$Pseudopipe_rescue_INPUTS/reference/Human"
export Pseudopipe_rescue_ANNOTATION_BEDS="$Pseudopipe_rescue_INPUTS/annotation_beds"
export Pseudopipe_rescue_FOLDSEEK_DBS="$Pseudopipe_rescue_INPUTS/foldseek_dbs"
export Pseudopipe_rescue_SEED_DIR="$Pseudopipe_rescue_HOME/core/sequence_alignment/mmseqs2_seed"
export Pseudopipe_rescue_STAGES06="$Pseudopipe_rescue_HOME/core/sequence_alignment/pseudopipe_stages_0_6"
export Pseudopipe_rescue_STAGES714="$Pseudopipe_rescue_HOME/core/sequence_alignment/tfasty_stages_7_14"
export Pseudopipe_rescue_STAGES714_MODULES="$Pseudopipe_rescue_STAGES714/modules"
export Pseudopipe_rescue_FE="$Pseudopipe_rescue_PANEL_OUT/frontend"                     # the front end: ref/ results/ scripts/ (runRescuePanel.sh init creates it)
export Pseudopipe_rescue_EXPECTED_CHR21="$Pseudopipe_rescue_INPUTS/example_chr21/expected_chr21"   # the chr21 record (example bundle), Step 10 --compare
export RESCUE_CONFIG="$Pseudopipe_rescue_PANEL_OUT/rescue.config"
export RESCUE_FOLDREC_PY="$Pseudopipe_rescue_HOME/core/rescue_evaluation/foldrec.py"
# ---- cluster settings (README Step 1)
if [ -f "$Pseudopipe_rescue_HOME/config/cluster.env" ]; then
  set -a; source "$Pseudopipe_rescue_HOME/config/cluster.env"; set +a     # exported: the drivers and the job scripts run as child processes
else
  echo "[env] config/cluster.env not found: cp config/cluster.env.example config/cluster.env and edit it (README Step 1)" >&2
fi
export CONDA_ENV="${CONDA_ENV:-pseudopipe_rescue}"
if [ -z "${CPU_PARTITION:-}" ]; then
  echo "[env] WARNING CPU_PARTITION is not set: downloads (Step 3) and the preflight (Step 4) work, but every job submission refuses until config/cluster.env names a CPU partition (README Step 1); re-source bin/env.sh after editing it." >&2
else
  export SBATCH_PARTITION="$CPU_PARTITION"          # sbatch: the environment overrides every '#SBATCH --partition' header
fi
[ -n "${ACCOUNT:-}" ] && export SBATCH_ACCOUNT="$ACCOUNT"
[ -n "${QOS:-}" ] && export SBATCH_QOS="$QOS"
export ARRAY_PARTITION="${ARRAY_PARTITION:-${CPU_PARTITION:-}}"
export GPU_PARTITION="${GPU_PARTITION:-gpu}"
export GPU_CONSTRAINT="${GPU_CONSTRAINT-a100}"   # may be set empty on purpose (no --constraint)
export REQUEUE="${REQUEUE:-1}"
export ENV_SETUP="${ENV_SETUP:-}"
export COLABFOLD_ROOT="${COLABFOLD_ROOT:-}"
export COLABFOLD_PY="${COLABFOLD_PY:-${COLABFOLD_ROOT:+$COLABFOLD_ROOT/colabfold-conda/bin/python3.10}}"
export COLABFOLD_DATA="${COLABFOLD_DATA:-${COLABFOLD_ROOT:+$COLABFOLD_ROOT/colabfold}}"
export WISECONFIGDIR="${WISECONFIGDIR:-${CONDA_PREFIX:-$HOME/.conda/envs/$CONDA_ENV}/share/wise2/wisecfg}"
mkdir -p "$Pseudopipe_rescue_SEED_OUT/logs" "$Pseudopipe_rescue_TFASTY_OUT/logs" "$Pseudopipe_rescue_TFASTY_OUT/launchers" "$Pseudopipe_rescue_PANEL_OUT/logs"
# ---- command variables (PseudoPipe 2.0 style)
export downloadInputs="$Pseudopipe_rescue_HOME/bin/downloadInputs.sh"
export processInputs="$Pseudopipe_rescue_HOME/bin/processInputs.sh"
export runSeed="$Pseudopipe_rescue_HOME/bin/runSeed.sh"
export runTfasty="$Pseudopipe_rescue_HOME/bin/runTfasty.sh"
export runRescuePanel="$Pseudopipe_rescue_HOME/bin/runRescuePanel.sh"
export genResults="$Pseudopipe_rescue_HOME/bin/genResults.sh"
case ":$PATH:" in *":$Pseudopipe_rescue_HOME/bin:"*) ;; *) export PATH="$Pseudopipe_rescue_HOME/bin:$PATH";; esac
echo "[env] Pseudopipe_rescue_HOME=$Pseudopipe_rescue_HOME"
echo "[env] run folder: $Pseudopipe_rescue_RUN_ROOT  (input/ output/ results/)"
echo "[env] partition=$SBATCH_PARTITION tfasty_arrays=$ARRAY_PARTITION gpu=$GPU_PARTITION${GPU_CONSTRAINT:+/$GPU_CONSTRAINT} conda=$CONDA_ENV colabfold=${COLABFOLD_PY:-UNSET}"
