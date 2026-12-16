#!/bin/bash
# ==============================================================================
# check_tfasty_completeness.sh -- did the TFASTY stage (PseudoPipe stages 7-14) of one chromosome finish completely?
#
#   bash check_tfasty_completeness.sh <chr> [run_root]       run_root defaults to Pseudopipe_rescue_TFASTY_OUT (bin/env.sh)
# Reads <run_root>/chr<N>/pipeline.log -- never run_metrics.txt's "TFASTY Output" line, which always reads 0 -- and
# checks, per strand: 'Merged N alignments' equals the N of 'Created M chunks (N sequences, 500/chunk)'; no 'TFASTY
# merge incomplete'; sacct reports every task of every TFASTY array COMPLETED (a requeued task counts by its final state);
# step_3/<N>.fasta.raw.gff exists and is non-empty (its record count is reported next to the input count); the final
# <N>.sptrembl.all.{gff,fa} are non-empty.
# Counts (run_metrics.txt, last TOTALS block): Final Genes per strand and in total. Final/TFASTY_Input outside 0.45-0.65
# is a WARN; one strand below 0.6 of its sibling, the signature of a lost TFASTY chunk, is a FAIL.
# Output: the report on stdout and in Pseudopipe_rescue_TFASTY_OUT/checks/completeness_chr<N>.txt, last line 'RESULT: PASS' or
# 'RESULT: FAIL'. Exit 0 = PASS, 1 = FAIL (or no pipeline.log). bin/runTfasty.sh --check runs it per chromosome.
# ==============================================================================
set -eo pipefail
CHR=${1:?usage: check_tfasty_completeness.sh <chr> [run_root]}
RUN=${2:-${Pseudopipe_rescue_TFASTY_OUT:?source bin/env.sh first}}
TFO=${Pseudopipe_rescue_TFASTY_OUT:?source bin/env.sh first}
CK=$TFO/checks; mkdir -p "$CK"
D=$RUN/chr$CHR; LOG=$D/pipeline.log
OUT=$CK/completeness_chr$CHR.txt
FAIL=0
{
echo "chr$CHR  run=$RUN  log=$LOG  checked=$(date -Is)"
[ -s "$LOG" ] || { echo "FAIL: no pipeline.log"; exit 1; }
grep -q "TFASTY merge incomplete" "$LOG" && { echo "FAIL: 'TFASTY merge incomplete' present"; FAIL=1; }
declare -A CREATED MERGED ARR
# The two strands run in parallel and their lines interleave: 'Created N chunks' follows its own 'Stage 7-9 ... (strand)' header;
# 'Submitted job array' carries the strand in the logger name (FastaAlignStageParallel_<chr>_<strand>); 'Merged N alignments' is
# attributed by the 'Cleaned up temp directory: .../pgenes/<strand>/...' line that follows it.
while IFS=$'\t' read -r key strand val; do
  case "$key" in
    CREATED) CREATED[$strand]=$val;;
    ARR)     ARR[$strand]="${ARR[$strand]:-}$val ";;
    MERGED)  MERGED[$strand]=$val;;
  esac
done < <(python3 - "$LOG" "$CHR" <<'PY'
import re, sys
log, chrom = sys.argv[1], sys.argv[2]
strand, pending = "", None
for ln in open(log, errors="replace"):
    m = re.search(r"Stage 7-9: FASTA Alignment \(PARALLEL\) - chr%s \((plus|minus)\)" % re.escape(chrom), ln)
    if m: strand = m.group(1)
    m = re.search(r"Created (\d+) chunks \((\d+) sequences", ln)
    if m and strand: print(f"CREATED\t{strand}\t{m.group(2)}")
    m = re.search(r"FastaAlignStageParallel_%s_(plus|minus) - INFO - Submitted job array (\d+)" % re.escape(chrom), ln)
    if m: print(f"ARR\t{m.group(1)}\t{m.group(2)}")
    m = re.search(r"Merged (\d+) alignments", ln)
    if m: pending = m.group(1)
    m = re.search(r"Cleaned up temp directory: .*/pgenes/(plus|minus)/", ln)
    if m and pending is not None:
        print(f"MERGED\t{m.group(1)}\t{pending}"); pending = None
PY
)
for s in plus minus; do
  c=${CREATED[$s]:-NA}; m=${MERGED[$s]:-NA}
  if [ "$c" = "NA" ] && grep -q "stamp" "$D/pgenes/$s/stamp/"* 2>/dev/null; then echo "$s: stage 7-9 skipped by .stamp (completed in an earlier run) -- see pipeline.log.before_*"; fi
  echo "$s: Created sequences=$c  Merged alignments=$m  arrays='${ARR[$s]:-}'"
  [ "$c" != "NA" ] && [ "$c" = "$m" ] || { [ "$c" = "NA" ] && [ "$m" = "NA" ] && [ -s "$D/pgenes/$s/pgenes/$CHR.sptrembl.all.gff" ] || { echo "FAIL: $s Merged != Created"; FAIL=1; }; }
  raw=$D/pgenes/$s/step_3/$CHR.fasta.raw.gff
  if [ -s "$raw" ]; then n=$(grep -vc '^#' "$raw" || true); echo "$s: step_3 raw.gff records=$n (input $c)"; else echo "$s: step_3 raw.gff MISSING"; FAIL=1; fi
  g=$D/pgenes/$s/pgenes/$CHR.sptrembl.all.gff; f=$D/pgenes/$s/pgenes/$CHR.sptrembl.all.fa
  if [ -s "$g" ] && [ -s "$f" ]; then echo "$s: final gff rows=$(($(wc -l < "$g")-1)) fa records=$(grep -c '^>' "$f")"; else echo "FAIL: $s final sptrembl.all.{gff,fa} missing/empty"; FAIL=1; fi
  for a in ${ARR[$s]:-}; do
    st=$(sacct -j "$a" -X --format=JobID,State -n -P | awk -F'|' '$1 ~ /_[0-9]+$/ {print $1"\t"$2}' | sort -k1,1 -u)
    tot=$(echo "$st" | grep -c . || true); comp=$(echo "$st" | grep -c 'COMPLETED' || true)
    # requeued tasks: keep the final state per task id (sacct -X lists one row per task; a requeued task shows its last state)
    other=$(echo "$st" | grep -v COMPLETED | cut -f2 | sort | uniq -c | tr '\n' ' ' || true)
    echo "$s: array $a tasks=$tot COMPLETED=$comp other='${other}'"
    [ "$tot" -gt 0 ] && [ "$tot" = "$comp" ] || { echo "FAIL: array $a not all COMPLETED"; FAIL=1; }
  done
done
# counts from the LAST TOTALS block of run_metrics.txt
ext () { grep -A"$1" "$2" "$3" 2>/dev/null | grep "$4" | tail -1 | awk '{print $3}' || true; }   # never aborts under set -e
newF=$(ext 3 "^TOTALS:" "$D/run_metrics.txt" "Final Genes")
inp=$(ext 1 "^TOTALS:" "$D/run_metrics.txt" "TFASTY Input")
pl=$(ext 3 "^chr${CHR}_plus:" "$D/run_metrics.txt" "Final Genes")
mi=$(ext 3 "^chr${CHR}_minus:" "$D/run_metrics.txt" "Final Genes")
fr=$(python3 -c "n='$newF'; i='$inp'; print(f'{int(n)/int(i):.3f}' if n and i and int(i) else 'NA')")
sib=$(python3 -c "a,b=int('$pl' or 0),int('$mi' or 0); print(f'{min(a,b)/max(a,b):.2f}' if max(a,b) else 'NA')")
echo "counts: Final Genes new=$newF (plus $pl / minus $mi; strand ratio $sib)  Final/TFASTY_Input=$fr (input $inp)"
python3 - "$fr" "$sib" <<'PY' || FAIL=1
import sys
f, s = sys.argv[1:3]
ok = True
# the 0.45-0.65 band is an expectation, reported as WARN (chrY, repeat-rich and ampliconic, sits at 0.40 with every array
# complete); the only count-based failure is one strand far below its sibling: a lost TFASTY chunk
if f != "NA" and not (0.45 <= float(f) <= 0.65): print(f"WARN: Final/TFASTY_Input {f} outside 0.45-0.65 (reported, not a failure)")
if s != "NA" and float(s) < 0.6: print(f"FAIL: one strand far below its sibling (ratio {s}) -- a chunk finished without its merge (the silent-loss signature)"); ok = False
sys.exit(0 if ok else 1)
PY
echo "run_metrics.txt 'TFASTY Output 0 (0.0%)' + WARNING = known artifact (genome_wide_runner.py:109-113), ignored by design."
echo "RESULT: $([ $FAIL -eq 0 ] && echo PASS || echo FAIL)"
} | tee "$OUT"
grep -q "^RESULT: PASS" "$OUT"
