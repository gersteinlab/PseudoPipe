#!/usr/bin/env bash
#SBATCH --job-name=rescue_foldseek
#SBATCH --partition=day
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
# run_foldseek.sbatch -- collect a chromosome's AlphaFold2 models, check them against the peptide set, and run Foldseek fold recognition.
# (1) links every fold_chunks/chunk_*/<jobname>_unrelaxed_rank_001_*.pdb into fold/; (2) reconciles n(fasta) == n(a3m) == n(rank_001)
# name for name -- on a failure it refolds the incomplete chunks through refold_missing.sh (at most RESCUE_FOLD_RETRY_MAX times) or
# writes a STOP line; (3) searches the models against CATH50, PDB and AlphaFold-SwissProt (Foldseek, in that order) and merges the hit tables.
# Runs on a compute node (Foldseek needs the memory). Submitted by run_msa.sbatch after the fold array (--dependency=afterany):
#   sbatch --export=ALL,RESCUE_CONFIG=<cfg>,RESCUE_CHR=<N>[,RESCUE_FOLD_RETRY=k] -o chr<N>/structure/logs/foldrec_%j.log run_foldseek.sbatch
# Inputs : chr<N>/structure/{pep/peptides_fold.fa, msa/*.a3m, fold_chunks/chunk_*/}; the Foldseek databases in RESCUE_FOLDSEEK_DBS
#          (rescue.config; Pseudopipe_rescue_FOLDSEEK_DBS from bin/env.sh when the config has no such key).
# Outputs: structure/fold/ (links), structure/logs/reconcile.txt, structure/foldrec/{query/, query_manifest.txt, hits_CATH50.tsv,
#          hits_PDB.tsv, hits_SwissProt.tsv, foldrec_hits.tsv}; on a refold one line each in logs/_jobids.txt and logs/PROGRESS.md.
# Exit   : 0 done; 1 when the models do not reconcile (after a submitted refold chain, or with a **STOP** line in logs/PROGRESS.md),
#          when a Foldseek database is missing, or when a search fails.
set -eo pipefail
source "${RESCUE_CONFIG:?}"
cd "$RESCUE_LANE"
W="$RESCUE_RESULTS/structure"
CH="chr${RESCUE_CHR}"
echo "[foldrec:$CH] job=$SLURM_JOB_ID host=$(hostname) start=$(date -Is)"
mkdir -p "$W/fold"
for p in "$W"/fold_chunks/chunk_*/*_unrelaxed_rank_001_*.pdb; do
  [ -e "$p" ] || continue
  ln -sfn "$(readlink -f "$p")" "$W/fold/$(basename "$p")"
done
# the reconcile runs with `set +e`: under `set -eo pipefail` a failing `python | tee` would abort the script before the STOP line is written
set +e
python3 - "$W" "$CH" <<'PY' | tee "$W/logs/reconcile.txt"
import glob, os, sys
w, ch = sys.argv[1:3]
fa = [l[1:].split()[0] for l in open(f"{w}/pep/peptides_fold.fa") if l.startswith(">")]
a3m = sorted(os.path.basename(f)[:-4] for f in glob.glob(f"{w}/msa/*.a3m"))
pdb = sorted(os.path.basename(f).split("_unrelaxed_rank_001_")[0] for f in glob.glob(f"{w}/fold/*_unrelaxed_rank_001_*.pdb"))
print(f"[reconcile:{ch}] n(fasta)={len(fa)} n(a3m)={len(a3m)} n(rank_001)={len(pdb)}")
ok = sorted(fa) == a3m == pdb and len(set(pdb)) == len(pdb)
if not ok:
    print(f"[reconcile:{ch}] FAILED  missing_models={sorted(set(fa)-set(pdb))[:10]} extra_models={sorted(set(pdb)-set(fa))[:10]}")
print(f"[reconcile:{ch}] {'OK name-for-name' if ok else 'RECONCILE FAILED'}")
sys.exit(0 if ok else 1)
PY
RC=${PIPESTATUS[0]}
set -e
if [ "$RC" -ne 0 ]; then
  # bounded automatic retry: refold ONLY the incomplete chunks (fresh dirs, the same fold parameters), nodes with a recorded broken GPU
  # excluded; the retry chain has its own Foldseek + CALL, so this job exits 1 and its own CALL (afterok) is cancelled.
  R=${RESCUE_FOLD_RETRY:-0}; RMAX=${RESCUE_FOLD_RETRY_MAX:-2}
  if [ "$R" -lt "$RMAX" ] && RESCUE_FOLD_RETRY=$((R + 1)) bash "$RESCUE_SCRIPTS/refold_missing.sh" "automatic retry $((R + 1))/$RMAX after reconcile failure in job $SLURM_JOB_ID"; then
    exit 1
  fi
  echo "- $(date -Is) **STOP** $CH fold batch does NOT reconcile (job $SLURM_JOB_ID; automatic retries used $R/$RMAX) -- see $W/logs/reconcile.txt" >> logs/PROGRESS.md; exit 1
fi
# Foldseek fold recognition. Absolute paths: the query dir is populated with symlinks, and links to a relative model dir would resolve
# against the query dir ("No structures found in given input").
DBDIR="${RESCUE_FOLDSEEK_DBS:-${Pseudopipe_rescue_FOLDSEEK_DBS:?Pseudopipe_rescue_FOLDSEEK_DBS unset -- source bin/env.sh}}"
FOLDDIR=$(readlink -f "$W/fold")
OUTDIR=$(readlink -f -m "$W/foldrec")
QUERY_DIR=$OUTDIR/query
TMP=$OUTDIR/_tmp_search
mkdir -p "$OUTDIR" "$QUERY_DIR" "$TMP"
set +u; [ -n "${ENV_SETUP:-}" ] && source "$ENV_SETUP"; module load miniconda 2>/dev/null || true; conda activate "${CONDA_ENV:-pseudopipe_rescue}"; set -u
THREADS=${SLURM_CPUS_PER_TASK:-8}
# query dir: one rank_001 model per jobname, named exactly {jobname}.pdb so the Foldseek `query` column is the jobname (joins peptide_metrics.tsv)
rm -f "$QUERY_DIR"/*.pdb            # scoped to this chromosome's own query dir
for p in "$FOLDDIR"/*_unrelaxed_rank_001_*.pdb; do
  [ -e "$p" ] || continue
  b=$(basename "$p"); key=${b%%_unrelaxed_rank_001_*}
  ln -sf "$p" "$QUERY_DIR/${key}.pdb"
done
NQ=$(find "$QUERY_DIR" -maxdepth 1 -name '*.pdb' | wc -l)
echo "[$(date +%H:%M:%S)] query=$QUERY_DIR n_pdb=$NQ"
# the manifest lists the keys this search covered, so the CALL can tell "searched, nothing significant" from "never searched"
find "$QUERY_DIR" -maxdepth 1 -name '*.pdb' -printf '%f\n' | sed 's/\.pdb$//' | sort \
    > "$OUTDIR/query_manifest.txt"
echo "[$(date +%H:%M:%S)] query_manifest.txt: $(wc -l < "$OUTDIR/query_manifest.txt") keys"
FMT="query,target,evalue,bits,prob,fident,alnlen,qlen,tlen,alntmscore,lddt"
run_db () {
  local db="$1" label="$2"
  [ -f "$DBDIR/${db}.dbtype" ] || { echo "ERROR: Foldseek database $label missing ($DBDIR/$db): a missing database would silently change every CALL"; exit 1; }
  local out="$OUTDIR/hits_${label}.tsv"
  echo "[$(date +%H:%M:%S)] searching vs $label ..."
  foldseek easy-search "$QUERY_DIR" "$DBDIR/$db" "$out" "$TMP" \
      -s 9.5 -e 100 --max-seqs 2000 --threads "$THREADS" \
      --format-output "$FMT" 2>&1 | tail -2
  awk -v d="$label" 'BEGIN{OFS="\t"} {print d,$0}' "$out" > "$out.tmp" && mv "$out.tmp" "$out"
  echo "  -> $out ($(wc -l < "$out") rows)"
}
# order matters: the `cat hits_*.tsv` glob order CATH50 -> PDB -> SwissProt breaks E-value ties (the CALL's best-hit sort is stable)
run_db cath50         CATH50
run_db pdb            PDB
run_db afdb_swissprot SwissProt
MERGED=$OUTDIR/foldrec_hits.tsv
{ echo -e "db\tquery\ttarget\tevalue\tbits\tprob\tfident\talnlen\tqlen\ttlen\talntmscore\tlddt";
  cat "$OUTDIR"/hits_*.tsv 2>/dev/null; } > "$MERGED"
echo "[$(date +%H:%M:%S)] merged -> $MERGED ($(($(wc -l < "$MERGED")-1)) hit rows)"
rm -rf "$TMP"
echo "[foldrec:$CH] done end=$(date -Is)"
