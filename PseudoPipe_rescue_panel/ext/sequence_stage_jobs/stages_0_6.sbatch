#!/bin/bash
#SBATCH --job-name=stages_0_6
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --partition=day
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# ==============================================================================
# stages_0_6.sbatch -- PseudoPipe stages 0-6 (E-value filter of the seed hits, protein_coding-only exon mask, overlap
# removal, merging, extension) for a batch of chromosomes, run serially in one job.
#
# Invocation (bin/runSeed.sh submits it afterok the seed search):
#   sbatch --export=ALL,CHRS="2 6 19 22" [--time=...] stages_0_6.sbatch
#   CHRS  space-separated chromosome names (1-22, X, Y)
# Inputs : Pseudopipe_rescue_SEED_OUT/output/chr<N>/chr<N>.mmseqs2.hits.tsv (seed_search.sbatch); the module Pseudopipe_rescue_SEED_DIR/run_stages_0_6.py,
#          which also needs Pseudopipe_rescue_STAGES06 (the inherited stage classes) and Pseudopipe_rescue_REF_DIR (GENCODE GTF, genome) from bin/env.sh
# Outputs: Pseudopipe_rescue_SEED_OUT/downstream/evalue_1e-04_recovered/pgenes/{plus,minus}/gff/extended/<N>.extended.{gff,fa} and
#          .../summary.json (one entry per chromosome); Pseudopipe_rescue_SEED_OUT/checks/stages_0_6_<date>_pre_{entries.json,md5.txt}
# run_stages_0_6.py rewrites summary.json with only the chromosomes of its own call, so this job backs the file up first
# and merges {**backup, **new} afterwards. The chromosomes already listed are PROTECTED: the job refuses to re-run one of
# them, checks afterwards that their summary entries are unchanged (JSON-equal; a change is fatal) and reports whether
# their extended files are md5-unchanged (an 'OK' line; a mismatch is listed by md5sum but does not fail the job). Never
# run two of these jobs at once on the same tree (the second would clobber the merge): chain them with --dependency=afterany.
# Exit codes: 1 = a protected chromosome was requested, run_stages_0_6.py failed, a protected summary entry changed, or
#   an extended file of a requested chromosome is missing; 0 = every requested chromosome has non-empty extended files
#   on both strands.
# ==============================================================================
set -eo pipefail
: "${CHRS:?CHRS='2 6 19 22'}"
: "${Pseudopipe_rescue_SEED_OUT:?source bin/env.sh first}"; : "${Pseudopipe_rescue_SEED_DIR:?}"; : "${Pseudopipe_rescue_PANEL_OUT:?}"
DS=$Pseudopipe_rescue_SEED_OUT/downstream/evalue_1e-04_recovered
SUMMARY=$DS/summary.json
CK=$Pseudopipe_rescue_SEED_OUT/checks
mkdir -p "$CK"
TAG="$(date +%Y%m%d_%H%M%S)"
echo "[stages_0_6] chrs='$CHRS' job=$SLURM_JOB_ID host=$(hostname) start=$(date -Is)"

# ---- BEFORE: backup summary.json, md5 + JSON copy of the PROTECTED chromosomes (everything already present)
[ -f "$SUMMARY" ] || { mkdir -p "$DS"; echo "{}" > "$SUMMARY"; echo "[stages_0_6] fresh tree: created empty $SUMMARY"; }
cp -p "$SUMMARY" "$SUMMARY.bak.$TAG"
echo "[stages_0_6] backup -> $SUMMARY.bak.$TAG"
python3 - "$SUMMARY" "$CK/stages_0_6_${TAG}_pre_entries.json" <<'PY'
import json, sys
d = json.load(open(sys.argv[1])); json.dump(d, open(sys.argv[2], "w"), indent=2, sort_keys=True)
print("[stages_0_6] protected entries:", sorted(d.keys()))
PY
PROT=$(python3 -c "import json;print(' '.join(json.load(open('$SUMMARY')).keys()))")
: > "$CK/stages_0_6_${TAG}_pre_md5.txt"
for c in $PROT; do for s in plus minus; do for e in gff fa; do
  f="$DS/pgenes/$s/gff/extended/$c.extended.$e"; [ -f "$f" ] && md5sum "$f" >> "$CK/stages_0_6_${TAG}_pre_md5.txt"
done; done; done
echo "[stages_0_6] pre md5 of $(wc -l < "$CK/stages_0_6_${TAG}_pre_md5.txt") protected extended files"
for c in $CHRS; do
  for x in $PROT; do [ "$x" = "$c" ] && { echo "[stages_0_6] REFUSE: chr$c already present in $SUMMARY (protected)"; exit 1; }; done
done

set +u; [ -n "${ENV_SETUP:-}" ] && source "$ENV_SETUP"; module load miniconda 2>/dev/null || true; conda activate "${CONDA_ENV:-pseudopipe_rescue}"; set -u
ARGS=(); for c in $CHRS; do ARGS+=(--chr "$c"); done
T0=$(date +%s)
python3 "$Pseudopipe_rescue_SEED_DIR/run_stages_0_6.py" --evalue 1e-04 --out-label evalue_1e-04_recovered "${ARGS[@]}"
echo "[stages_0_6] run_stages_0_6.py done in $(( $(date +%s) - T0 )) s"

# ---- AFTER: merge {**backup, **new} (new takes precedence), chromosome keys in numeric order
python3 - "$SUMMARY" "$SUMMARY.bak.$TAG" <<'PY'
import json, sys, pathlib
new_path, back_path = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
new_d = json.loads(new_path.read_text()) if new_path.exists() else {}
back_d = json.loads(back_path.read_text()) if back_path.exists() else {}
merged = {**back_d, **new_d}
def keyfn(k):
    try: return (0, int(k))
    except ValueError: return (1, k)
ordered = {k: merged[k] for k in sorted(merged.keys(), key=keyfn)}
new_path.write_text(json.dumps(ordered, indent=2))
print(f"[stages_0_6] merged {len(ordered)} chromosomes into {new_path}: {list(ordered.keys())}")
PY
# ---- verify: protected entries JSON-equal; protected extended files md5-unchanged
python3 - "$SUMMARY" "$CK/stages_0_6_${TAG}_pre_entries.json" <<'PY'
import json, sys
now = json.load(open(sys.argv[1])); pre = json.load(open(sys.argv[2]))
bad = [k for k in pre if now.get(k) != pre[k]]
print("[stages_0_6] protected entries JSON-equal:", "OK" if not bad else f"FAIL {bad}")
sys.exit(1 if bad else 0)
PY
if [ -s "$CK/stages_0_6_${TAG}_pre_md5.txt" ]; then md5sum -c --quiet "$CK/stages_0_6_${TAG}_pre_md5.txt" && echo "[stages_0_6] protected extended files md5-unchanged: OK"; else echo "[stages_0_6] no protected extended files (fresh tree)"; fi
for c in $CHRS; do for s in plus minus; do
  f="$DS/pgenes/$s/gff/extended/$c.extended"; [ -s "$f.gff" ] && [ -s "$f.fa" ] || { echo "[stages_0_6] MISSING $f.{gff,fa}"; exit 1; }
  echo "[stages_0_6] chr$c $s: $(grep -c . "$f.gff") extended GFF rows, $(grep -c '^>' "$f.fa") fasta records"
done; done
python3 - "$SUMMARY" "$CHRS" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
for c in sys.argv[2].split():
    s = d[c]; print(f"[stages_0_6] chr{c}: hits {s['hits_total']:,} extended {s['extended_total']:,} elapsed {s['elapsed_s']} s")
PY
echo "[stages_0_6] DONE end=$(date -Is)"
