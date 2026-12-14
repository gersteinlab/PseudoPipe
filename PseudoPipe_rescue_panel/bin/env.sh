#!/usr/bin/env bash
# Pseudopipe_rescue_panel -- environment (README Step 1). MUST be sourced, never executed:
#     source bin/env.sh <inputDir> <outputDir>
#   <inputDir>  where the reference and control data live (Step 2 fills <inputDir>/data/...)
#   <outputDir> where every run writes: seed/ tfasty/ lane/  (never inside the package)
# Same signature as PseudoPipe 2.0's bin/env.sh. Every path the pipeline uses is derived from these two
# directories plus config/cluster.env. The configs ship as templates whose ${PPR_*} references both loaders
# (bash `source` and the lane's utils/config.py) expand from this environment.
if [ "${BASH_SOURCE[0]:-}" = "$0" ]; then
  echo "[env] source this file, do not execute it:  source bin/env.sh <inputDir> <outputDir>" >&2; exit 2
fi
if [ $# -lt 2 ]; then echo "[env] usage: source bin/env.sh <inputDir> <outputDir>" >&2; return 2; fi
export PPR_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
mkdir -p "$1" "$2" || { echo "[env] cannot create $1 or $2" >&2; return 2; }
export PPR_DATA="$(cd "$1" && pwd)"
export PPR_OUT="$(cd "$2" && pwd)"
export PPR_LANE="$PPR_OUT/lane"
export PPR_SEED_OUT="$PPR_OUT/seed"
export PPR_TFASTY_OUT="$PPR_OUT/tfasty"
export PPR_REF_DIR="$PPR_DATA/data/reference/Human"
export PPR_ANNOTATION_BEDS="$PPR_DATA/data/annotation_beds"
export PPR_FOLDSEEK_DBS="$PPR_DATA/data/foldseek_dbs"
export PPR_SEED_DIR="$PPR_HOME/core/sequence_alignment/mmseqs2_seed"
export PPR_STAGES06="$PPR_HOME/core/sequence_alignment/pseudopipe_stages_0_6"
export PPR_STAGES714="$PPR_HOME/core/sequence_alignment/tfasty_stages_7_14"
export PPR_STAGES714_MODULES="$PPR_STAGES714/modules"
export PPR_FE="$PPR_LANE/frontend"                                            # the front end: ref/ results/ scripts/ (runRescuePanel.sh init creates it)
export PPR_EXPECTED_CHR21="$PPR_DATA/data/example_chr21/expected_chr21"       # the chr21 record (example bundle), Step 10 --compare
export RESCUE_CONFIG="$PPR_LANE/rescue.config"
export RESCUE_FOLDREC_PY="$PPR_HOME/core/rescue_evaluation/foldrec.py"
# ---- cluster settings (README Step 3)
if [ -f "$PPR_HOME/config/cluster.env" ]; then
  set -a; source "$PPR_HOME/config/cluster.env"; set +a     # exported: the drivers and the job scripts run as child processes
else
  echo "[env] config/cluster.env not found: cp config/cluster.env.example config/cluster.env and edit it (README Step 3)" >&2
fi
export CONDA_ENV="${CONDA_ENV:-genomics_toolkit}"
if [ -z "${PPR_CPU_PARTITION:-}" ]; then
  echo "[env] WARNING PPR_CPU_PARTITION is not set: downloads (Step 2) and the preflight (Step 4) work, but every job submission refuses until config/cluster.env names a CPU partition (README Step 3); re-source bin/env.sh after editing it." >&2
else
  export SBATCH_PARTITION="$PPR_CPU_PARTITION"          # sbatch: the environment overrides every '#SBATCH --partition' header
fi
[ -n "${PPR_SLURM_ACCOUNT:-}" ] && export SBATCH_ACCOUNT="$PPR_SLURM_ACCOUNT"
[ -n "${PPR_SLURM_QOS:-}" ] && export SBATCH_QOS="$PPR_SLURM_QOS"
export PPR_ARRAY_PARTITION="${PPR_ARRAY_PARTITION:-${PPR_CPU_PARTITION:-}}"
export PPR_GPU_PARTITION="${PPR_GPU_PARTITION:-gpu}"
export PPR_GPU_CONSTRAINT="${PPR_GPU_CONSTRAINT-a100}"   # may be set empty on purpose (no --constraint)
export PPR_SLURM_REQUEUE="${PPR_SLURM_REQUEUE:-1}"
export PPR_ENV_SETUP="${PPR_ENV_SETUP:-}"
export COLABFOLD_ROOT="${COLABFOLD_ROOT:-}"
export COLABFOLD_PY="${COLABFOLD_PY:-${COLABFOLD_ROOT:+$COLABFOLD_ROOT/colabfold-conda/bin/python3.10}}"
export COLABFOLD_DATA="${COLABFOLD_DATA:-${COLABFOLD_ROOT:+$COLABFOLD_ROOT/colabfold}}"
export WISECONFIGDIR="${WISECONFIGDIR:-${CONDA_PREFIX:-$HOME/.conda/envs/$CONDA_ENV}/share/wise2/wisecfg}"
mkdir -p "$PPR_SEED_OUT/logs" "$PPR_TFASTY_OUT/logs" "$PPR_TFASTY_OUT/launchers" "$PPR_LANE/logs"
# ---- command variables (PseudoPipe 2.0 style)
export downloadInputs="$PPR_HOME/bin/downloadInputs.sh"
export processInputs="$PPR_HOME/bin/processInputs.sh"
export runSeed="$PPR_HOME/bin/runSeed.sh"
export runTfasty="$PPR_HOME/bin/runTfasty.sh"
export runRescuePanel="$PPR_HOME/bin/runRescuePanel.sh"
export genResults="$PPR_HOME/bin/genResults.sh"
case ":$PATH:" in *":$PPR_HOME/bin:"*) ;; *) export PATH="$PPR_HOME/bin:$PATH";; esac
echo "[env] PPR_HOME=$PPR_HOME"
echo "[env] PPR_DATA=$PPR_DATA"
echo "[env] PPR_OUT=$PPR_OUT"
echo "[env] partition=$SBATCH_PARTITION tfasty_arrays=$PPR_ARRAY_PARTITION gpu=$PPR_GPU_PARTITION${PPR_GPU_CONSTRAINT:+/$PPR_GPU_CONSTRAINT} conda=$CONDA_ENV colabfold=${COLABFOLD_PY:-UNSET}"
