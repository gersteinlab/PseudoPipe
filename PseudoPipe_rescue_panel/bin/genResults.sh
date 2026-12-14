#!/usr/bin/env bash
# Step 10 -- aggregate the chromosome trees into the result tables (report.py aggregate), the sequence-rescue panel
# (report.py seq-rescue), the run report (report.py summary; needs sacct) and a flat per-locus table; --compare runs the chr21 acceptance comparison.
#   genResults.sh --tag <tag> --chrs "21" [--wait [--wait-max <hours>]] [--compare] [--allow-missing]
# --wait stops with exit 1 when a chromosome has a **STOP** line in lane/logs/PROGRESS.md or after --wait-max hours (default 48).
set -eo pipefail
: "${PPR_HOME:?source bin/env.sh first}"; : "${PPR_LANE:?}"
TAG=""; CHRS=""; WAIT=0; COMPARE=0; ALLOW=0; WAITMAX=48
while [ $# -gt 0 ]; do case "$1" in --tag) TAG=$2; shift 2;; --chrs) CHRS="$2"; shift 2;; --wait) WAIT=1; shift;; --wait-max) WAITMAX=$2; shift 2;; --compare) COMPARE=1; shift;; --allow-missing) ALLOW=1; shift;; *) echo "[results] unknown option $1" >&2; exit 2;; esac; done
[ -n "$TAG" ] && [ -n "$CHRS" ] || { echo "[results] usage: genResults.sh --tag <tag> --chrs \"21\" [--wait] [--compare]" >&2; exit 2; }
export RESCUE_CHR=${CHRS%% *}
cd "$PPR_LANE"
if [ "$WAIT" = 1 ]; then
  T0=$(date +%s)
  while :; do missing=""; for c in $CHRS; do
      [ -s "results/chr$c/positives_table.tsv" ] && continue
      if grep -q "\*\*STOP\*\* chr$c[ :]" logs/PROGRESS.md 2>/dev/null; then echo "[results] chr$c has a **STOP** line in logs/PROGRESS.md -- not waiting:"; grep "\*\*STOP\*\* chr$c[ :]" logs/PROGRESS.md | tail -2; exit 1; fi
      missing="$missing chr$c"; done
    [ -z "$missing" ] && break
    [ $(( $(date +%s) - T0 )) -lt $(( WAITMAX * 3600 )) ] || { echo "[results] waited $WAITMAX h; still missing:$missing -- giving up (see logs/PROGRESS.md, squeue)"; exit 1; }
    echo "[results] $(date -Is) waiting for:$missing"; sleep 300; done
fi
for c in $CHRS; do [ -s "results/chr$c/positives_table.tsv" ] || { echo "[results] chr$c has no positives_table.tsv (chain not finished or reporting failed: see lane/logs/PROGRESS.md)"; [ "$ALLOW" = 1 ] || exit 1; }; done
python3 scripts/report.py aggregate --chrs "$CHRS" --tag "$TAG" | tail -30
python3 scripts/report.py seq-rescue --tag "$TAG" || { echo "[results] ERROR report.py seq-rescue (sequence-rescue panel) failed; see above" >&2; [ "$ALLOW" = 1 ] || exit 1; }
set +e; python3 scripts/report.py summary --tag "$TAG" --chrs "$CHRS" --out "REPORT_${TAG}.md" 2>&1 | tail -5; RC_SUMMARY=${PIPESTATUS[0]}; set -e
[ "$RC_SUMMARY" -eq 0 ] || { echo "[results] ERROR report.py summary failed (rc=$RC_SUMMARY; it reads SLURM accounting through sacct)" >&2; [ "$ALLOW" = 1 ] || exit 1; }
# run record: package revision, tool versions, frozen-config md5s, input checksums, raw accounting
RR="results/RUN_RECORD_${TAG}.txt"
set +e   # the record is best-effort: a missing optional file must not abort the close-out
{ echo "package_revision: $(git -C "$PPR_HOME" rev-parse --short HEAD 2>/dev/null || echo no-git) ($(git -C "$PPR_HOME" describe --tags --always 2>/dev/null || echo untagged))"; echo "generated: $(date -Is) by genResults.sh --tag $TAG --chrs \"$CHRS\""
  echo "--- TOOL_VERSIONS.txt"; cat TOOL_VERSIONS.txt 2>/dev/null; echo "--- CONFIG_MD5.txt"; cat CONFIG_MD5.txt 2>/dev/null; echo "--- SCRIPTS_MD5.txt lines: $(wc -l < SCRIPTS_MD5.txt)"
  echo "--- input checksums"; md5sum "$PPR_REF_DIR/Homo_sapiens.GRCh38.pep.all.fa" "$PPR_DATA/data/pseudopipe_output/YJ/Homo_sapiens.GRCh38.pgene.txt" "$PPR_DATA/data/pseudopipe_output/ppipe_exons_hits.bed" 2>/dev/null
  for c in $CHRS; do md5sum "$PPR_REF_DIR/chromosomes/Homo_sapiens.GRCh38.dna.chromosome.$c.fa" "$PPR_REF_DIR/chromosomes/Homo_sapiens.GRCh38.dna_sm.chromosome.$c.fa" 2>/dev/null; done
  for db in cath50 pdb afdb_swissprot; do printf "%s version: " "$db"; tr "\n" " " < "$PPR_FOLDSEEK_DBS/$db.version" 2>/dev/null; echo; done
} > "$RR"
IDS=$(cat logs/_jobids.txt "$PPR_TFASTY_OUT/logs/_jobids.txt" "$PPR_SEED_OUT/logs/_jobids.txt" 2>/dev/null | grep -oE "[A-Za-z0-9_]+=[0-9]+" | cut -d= -f2 | awk '$1 >= 1000' | sort -un | tr "\n" "," | sed "s/,$//")   # every KEY=<jobid> of the three _jobids files (STAGES_0_6= has digits in its key)
if [ -n "$IDS" ] && sacct -j "$IDS" -P --format=JobID,JobName,Partition,State,ExitCode,Elapsed,Start,End,NodeList,MaxRSS > "results/sacct_${TAG}.txt" 2>/dev/null; then echo "[results] raw accounting -> results/sacct_${TAG}.txt ($(wc -l < "results/sacct_${TAG}.txt") rows)"; else echo "[results] note: sacct unavailable or no job ids; results/sacct_${TAG}.txt not written"; fi
set -e
echo "[results] run record -> $RR"
python3 - "$PPR_LANE/results/${TAG}_positives.tsv" "$PPR_LANE/results/${TAG}_pgenes.txt" <<'PY'
import csv, sys
src, dst = sys.argv[1:3]
rows = list(csv.DictReader((l for l in open(src) if not l.startswith("# ")), delimiter="\t"))
cols = ["locus_id", "chrom", "footprint", "parent_gene", "parent_ensp", "pep_len", "CALL", "E", "tm3di", "mean_plddt", "known_cand", "known_object", "repeat_clean"]
with open(dst, "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows:
        o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
print(f"[results] {len(rows)} positives -> {dst}")
PY
echo "[results] tables: results/${TAG}_{positives,objects,funnel,gateP}.tsv, results/seq_rescue_panel1_${TAG}.tsv, REPORT_${TAG}.md"
if [ "$COMPARE" = 1 ]; then
  python3 "$PPR_HOME/ext/helpers/compare_to_record.py" "$PPR_LANE" "${PPR_EXPECTED_CHR21:-$PPR_DATA/data/example_chr21/expected_chr21}" "$TAG" 21
fi
