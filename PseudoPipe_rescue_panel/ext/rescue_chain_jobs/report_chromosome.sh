#!/usr/bin/env bash
# report_chromosome.sh <DONE|EMPTY> -- the follow-up of one chromosome, run by assign_structure_calls.sbatch (CALL done) and by run_msa.sbatch (no
# peptides to fold).
#   always : per-candidate timing (report.py timing, appended to logs/timing_chr<N>.log; never fatal)
#   DONE   : the per-chromosome positives table (report.py positives: the vetting table that joins cds_guard.tsv; the GENCODE
#            flags are reporting only) -> results/chr<N>/positives_table.tsv, logs/positives_chr<N>.log, and two PROGRESS.md
#            lines ('REPORTING done', 'DONE')
# Exit: 0; 1 only when the positives table fails or is empty (a STOP line in PROGRESS.md).
source "${RESCUE_CONFIG:?}"
cd "$RESCUE_LANE"
ST=${1:-DONE}
CH="chr${RESCUE_CHR}"
python3 scripts/report.py timing >> "logs/timing_${CH}.log" 2>&1 || true
if [ "$ST" = DONE ]; then
  rm -f "$RESCUE_RESULTS/positives_table.tsv"   # the report is rebuilt from scratch: a stale copy must not satisfy the check below
  python3 scripts/report.py positives 2>&1 | tee "logs/positives_${CH}.log"; RC=${PIPESTATUS[0]}
  [ "$RC" -eq 0 ] && [ -s "$RESCUE_RESULTS/positives_table.tsv" ] || { echo "- $(date -Is) **STOP** $CH REPORTING FAILED: report.py positives rc=$RC, positives_table.tsv $([ -s "$RESCUE_RESULTS/positives_table.tsv" ] && echo written || echo absent) (see logs/positives_${CH}.log)" >> logs/PROGRESS.md; exit 1; }
  echo "- $(date -Is) $CH REPORTING done: $(grep -h '^\[positives\]' "logs/positives_${CH}.log" | head -1 | sed 's/^\[positives\] //')" >> logs/PROGRESS.md
  echo "- $(date -Is) $CH DONE (folded, called, reported)" >> logs/PROGRESS.md
fi
exit 0
