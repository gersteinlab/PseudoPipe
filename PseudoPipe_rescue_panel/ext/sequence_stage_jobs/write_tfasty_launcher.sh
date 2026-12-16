#!/bin/bash
#===============================================================================
# write_tfasty_launcher.sh -- writes one SLURM launcher script per chromosome for PseudoPipe stages 7-14 (the TFASTY
# re-alignment as a job array, then classification), E < 1e-04, protein_coding-only exon mask.
#
# Invocation (bin/runTfasty.sh calls it, then submits the launchers):
#   CHR_LIST="21 X" LAUNCHER_DIR=<dir> [ORCH_PARTITION=..] [ARRAY_PARTITION=..] [TASK_TIME=01:00:00] [ORCH_TIME=04:00:00] \
#     [SUFFIX=] bash write_tfasty_launcher.sh
#   ORCH_PARTITION  partition of the launcher itself, the orchestrator that polls its arrays (default SBATCH_PARTITION, else day)
#   ARRAY_PARTITION --slurm-partition of the TFASTY arrays (default: ARRAY_PARTITION of config/cluster.env, else SBATCH_PARTITION, else scavenge)
#   TASK_TIME       time limit of one TFASTY array task; ORCH_TIME: of the orchestrator (the titin region of chr2 needs
#                   16:00:00 / 23:59:00; every other chromosome fits the defaults)
#   SUFFIX          appended to the launcher's name, e.g. _rerun, so an earlier launcher stays as the record
# Inputs (bin/env.sh): Pseudopipe_rescue_HOME, Pseudopipe_rescue_STAGES714 (genome_wide_runner.py), Pseudopipe_rescue_REF_DIR (proteins, genome, GENCODE GTF),
#   Pseudopipe_rescue_SEED_OUT (the extended files written by stages_0_6.sbatch), Pseudopipe_rescue_TFASTY_OUT (output root; its logs/ and _no_blast/).
# Output: LAUNCHER_DIR/submit_recovered_chr<N><SUFFIX>.sh, executable, and one 'wrote ...' line per chromosome.
# Each launcher copies the chromosome's extended files into Pseudopipe_rescue_TFASTY_OUT/chr<N>/ (a copy, not a link: the pipeline writes
# intermediates beside them) and runs genome_wide_runner.py from stage 7 with --skip-blast-score-filtering, chunks of 500,
# at most 20 concurrent tasks, 1 CPU x 4G per array task; the orchestrator itself 4 CPU / 16G. The GTF argument and
# --blast-dirs are required by the runner but never read from stage 7 on, so the GENCODE GTF and an empty directory stand
# in. All paths are written into the launcher as text.
# Exit codes: 1 when a required variable is unset; 0 otherwise.
#===============================================================================
set -euo pipefail
: "${Pseudopipe_rescue_HOME:?source bin/env.sh first}"; : "${Pseudopipe_rescue_STAGES714:?}"; : "${Pseudopipe_rescue_REF_DIR:?}"; : "${Pseudopipe_rescue_TFASTY_OUT:?}"; : "${Pseudopipe_rescue_SEED_OUT:?}"
: "${CHR_LIST:?space-separated chromosomes, e.g. '21 X'}"; : "${LAUNCHER_DIR:?directory that receives the launchers}"
ORCH_PARTITION="${ORCH_PARTITION:-${SBATCH_PARTITION:-day}}"
ARRAY_PARTITION="${ARRAY_PARTITION:-${ARRAY_PARTITION:-${SBATCH_PARTITION:-scavenge}}}"
TASK_TIME="${TASK_TIME:-01:00:00}"
ORCH_TIME="${ORCH_TIME:-04:00:00}"
SUFFIX="${SUFFIX:-}"

for CHR in $CHR_LIST; do
cat > "${LAUNCHER_DIR}/submit_recovered_chr${CHR}${SUFFIX}.sh" <<EOF
#!/bin/bash
#===============================================================================
# TFASTY stage (PseudoPipe stages 7-14) of the rescue panel — chr${CHR} — E<1e-04 —
# protein_coding-only masking. Orchestrator on ${ORCH_PARTITION}; TFASTY arrays on ${ARRAY_PARTITION}.
#===============================================================================
#SBATCH --job-name=tfasty_chr${CHR}
#SBATCH --output=${Pseudopipe_rescue_TFASTY_OUT}/logs/tfasty_chr${CHR}_%j.out
#SBATCH --error=${Pseudopipe_rescue_TFASTY_OUT}/logs/tfasty_chr${CHR}_%j.err
#SBATCH --time=${ORCH_TIME}
#SBATCH --partition=${ORCH_PARTITION}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G

set -e

PROJECT_ROOT="${Pseudopipe_rescue_HOME}"
PIPELINE_DIR="${Pseudopipe_rescue_STAGES714}"
RUNNER="\${PIPELINE_DIR}/genome_wide_runner.py"
GENOME_DIR="${Pseudopipe_rescue_REF_DIR}"
PROTEIN_FA="\${GENOME_DIR}/Homo_sapiens.GRCh38.pep.all.fa"
ENSEMBL_GTF="\${GENOME_DIR}/gencode.v48.annotation.gtf"
BLAST_DIR="${Pseudopipe_rescue_TFASTY_OUT}/_no_blast"

CHR="${CHR}"
MMSEQS2_SRC="${Pseudopipe_rescue_SEED_OUT}/downstream/evalue_1e-04_recovered"
OUTPUT_DIR="${Pseudopipe_rescue_TFASTY_OUT}/chr\${CHR}"

CHUNK_SIZE=500
MAX_CONCURRENT=20
MEM_PER_CPU="4G"
TASK_TIME="${TASK_TIME}"

echo "=== TFASTY stage (PseudoPipe stages 7-14): chr\${CHR}, E<1e-04, orchestrator ${ORCH_PARTITION} (${ORCH_TIME}), arrays ${ARRAY_PARTITION} (task limit ${TASK_TIME}) ==="
echo "  Source: \${MMSEQS2_SRC}"
echo "  Output: \${OUTPUT_DIR}"
echo "  Job: \${SLURM_JOB_ID} Host: \$(hostname)"
echo "  Started: \$(date)"

# A previous pipeline.log is copied aside before the launcher's tee truncates it.
if [ -f "\${OUTPUT_DIR}/pipeline.log" ]; then
    cp -p "\${OUTPUT_DIR}/pipeline.log" "\${OUTPUT_DIR}/pipeline.log.before_\${SLURM_JOB_ID}"
fi

# Copy extended files (must be a copy; the pipeline writes intermediates alongside)
for STRAND in plus minus; do
    DEST="\${OUTPUT_DIR}/pgenes/\${STRAND}/gff/extended"
    mkdir -p "\${DEST}"
    cp "\${MMSEQS2_SRC}/pgenes/\${STRAND}/gff/extended/\${CHR}.extended.gff" "\${DEST}/"
    cp "\${MMSEQS2_SRC}/pgenes/\${STRAND}/gff/extended/\${CHR}.extended.fa"  "\${DEST}/"
    echo "  \${STRAND}: \$(wc -l < "\${DEST}/\${CHR}.extended.gff") GFF entries"
done

cd "\$PROJECT_ROOT"
[ -n "\${ENV_SETUP:-}" ] && source "\$ENV_SETUP"
module load miniconda 2>/dev/null || true
set +u; conda activate "\${CONDA_ENV:-pseudopipe_rescue}" 2>/dev/null || true; set -u
mkdir -p "\$BLAST_DIR"

python3 "\$RUNNER" \\
    --output-dir "\$OUTPUT_DIR" \\
    --protein-fasta "\$PROTEIN_FA" \\
    --genome-dir "\$GENOME_DIR" \\
    --blast-dirs "\$BLAST_DIR" \\
    --blast-pattern 'split.*\\.Out' \\
    --ensembl-gtf "\$ENSEMBL_GTF" \\
    --chromosomes \$CHR \\
    --workers 2 \\
    --tfasty36-path tfasty36 \\
    --start-stage 7 \\
    --skip-blast-score-filtering \\
    --tfasty-chunk-size "\$CHUNK_SIZE" \\
    --tfasty-max-concurrent "\$MAX_CONCURRENT" \\
    --tfasty-mem-per-cpu "\$MEM_PER_CPU" \\
    --tfasty-time-limit "\$TASK_TIME" \\
    --slurm-partition ${ARRAY_PARTITION} \\
    2>&1 | tee "\${OUTPUT_DIR}/pipeline.log"

echo "=== Done chr\${CHR}: \$(date) ==="
EOF
chmod +x "${LAUNCHER_DIR}/submit_recovered_chr${CHR}${SUFFIX}.sh"
echo "wrote submit_recovered_chr${CHR}${SUFFIX}.sh (orchestrator ${ORCH_PARTITION} ${ORCH_TIME}; arrays ${ARRAY_PARTITION}, task limit ${TASK_TIME})"
done
