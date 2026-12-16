#!/usr/bin/env bash
# filter_candidates.sh -- the front-end filters of the candidate pool, one subcommand per step:
#     bash filter_candidates.sh <corroborate|rmsk|filter|poold> <OUT_DIR>
# The front end (run_frontend.sbatch) runs: build_candidate_pool.py build -> corroborate -> build_candidate_pool.py assemble
# -> rmsk -> filter -> poold.
# corroborate OUT  subtract the PseudoPipe v1 calls and flag annotation overlaps.
#     reads  OUT/candidates.bed (BED6: chrom start end cand_id score strand), the v1 table $V1, the annotation BEDs
#            $ANN/gw_pseudo_{v27,v43,v48,ensembl}.bed + $ANN/gw_cds.bed (built from the genome-wide GTFs), and
#            $REF/gencode.v48.2wayconspseudos.gtf (once, to build LREF/gencode_2way.bed when it is absent)
#     writes OUT/v1_calls.bed, OUT/candidates.sorted.bed, OUT/not_in_v1.bed (no overlap with any v1 call),
#            OUT/flags_not_in_v1/<set>.candids.txt (cand_ids of not-in-v1 candidates overlapping each annotation set) and
#            OUT/flags_all/<set>.candids.txt (the same for every candidate; reporting only); any_pseudo = union of
#            the five pseudogene sets, cds_overlap kept apart
# rmsk OUT         LREF/rmsk.hg38.genome.bed, the genome-wide RepeatMasker BED6 (chrom start end class|family|name . strand;
#                  chr1-22/X/Y/M, sorted): a symlink to the pre-built copy under $Pseudopipe_rescue_INPUTS/reference/rmsk/ when
#                  present, else built from rmsk.txt.gz (copied from there or downloaded from UCSC)
# filter OUT       repeat coverage per candidate, then three filters in order: not in v1 (column 19 in_v1==0),
#                  RepeatMasker coverage < 0.5 (repeat_clean==1), no protein-coding CDS overlap (column 26 cds_overlap==0).
#     reads  OUT/rescue_candidates.tsv (from build_candidate_pool.py assemble), OUT/candidates.bed,
#            LREF/rmsk.hg38.genome.bed
#     writes OUT/_repeat_coverage.tsv (cand_id, fraction covered by repeats), OUT/frontend_pass.tsv (the surviving
#            rescue_candidates rows + repeat_overlap_frac repeat_clean), OUT/frontend_funnel.tsv (stage filter count)
# poold OUT        pool D = frontend_pass.tsv rows with identity (column 9) < 0.70 -> OUT/poolD.tsv
# Paths come from bin/env.sh (Pseudopipe_rescue_INPUTS = the run folder's input/, required by corroborate; Pseudopipe_rescue_REF_DIR and Pseudopipe_rescue_ANNOTATION_BEDS default to
# their places under it); LREF is the rescue folder's frontend/ref next to this scripts/ folder. bedtools is taken from PATH,
# else from the conda env $CONDA_ENV (default pseudopipe_rescue).
# Exit 1 on a missing input ("ERROR: missing <file>" / "missing <bed>"), when bedtools is missing ("ERROR: bedtools not
# available" from corroborate, "ERROR: bedtools not found (need pseudopipe_rescue)" from filter) and on a corrupt rmsk.txt.gz.
set -eo pipefail
CMD=${1:?corroborate|rmsk|filter|poold}; OUT=${2:?out dir}
ROOT=${Pseudopipe_rescue_INPUTS:-}
REF=${Pseudopipe_rescue_REF_DIR:-$ROOT/reference/Human}
V1=$ROOT/pseudopipe/Homo_sapiens.GRCh38.pgene.txt
ANN=${Pseudopipe_rescue_ANNOTATION_BEDS:-$ROOT/annotation_beds}
LREF=$(dirname "$(dirname "$(readlink -f "$0")")")/ref
flag () {  # $1 annotation bed  $2 label  $3 -a bed  $4 outdir  -> $4/$2.candids.txt = cand_ids of $3 overlapping $1
    bedtools intersect -u -a "$3" -b "$1" | cut -f4 | sort -u > "$4/$2.candids.txt"
    echo "[corroborate] $2 ($(basename "$4")): $(wc -l < "$4/$2.candids.txt") candidates overlap"
}
count_per_chromosome () {  # $1 tsv with a header and chrom in column 2  $2 line prefix  -> "<prefix>chr1=N chr2=M ... "
    awk -F'\t' 'NR>1{print $2}' "$1" | sort | uniq -c | sort -k2,2V | awk '{printf "%s=%s ", $2, $1} END{print ""}' | sed "s/^/$2/"
}
case $CMD in
corroborate)
    : "${Pseudopipe_rescue_INPUTS:?source bin/env.sh first}"
    mkdir -p "$OUT/flags_not_in_v1" "$OUT/flags_all" "$LREF"
    if ! command -v bedtools >/dev/null 2>&1; then set +u; module load miniconda 2>/dev/null || true; [ -n "${ENV_SETUP:-}" ] && source "$ENV_SETUP"; conda activate "${CONDA_ENV:-pseudopipe_rescue}"; set -u; fi
    command -v bedtools >/dev/null || { echo "ERROR: bedtools not available"; exit 1; }
    echo "[corroborate] bedtools: $(bedtools --version)"
    awk -F'\t' 'NR>1 { s=$2-1; if(s<0)s=0; print "chr"$1"\t"s"\t"$3"\t"$5"\t.\t"$4 }' "$V1" | sort -k1,1 -k2,2n > "$OUT/v1_calls.bed"
    echo "[corroborate] v1 calls (genome-wide): $(wc -l < "$OUT/v1_calls.bed")"
    sort -k1,1 -k2,2n "$OUT/candidates.bed" > "$OUT/candidates.sorted.bed"
    bedtools intersect -v -a "$OUT/candidates.sorted.bed" -b "$OUT/v1_calls.bed" > "$OUT/not_in_v1.bed"
    N_ALL=$(wc -l < "$OUT/candidates.sorted.bed"); N_NIV=$(wc -l < "$OUT/not_in_v1.bed")
    echo "[corroborate] candidates total=$N_ALL  not_in_v1=$N_NIV  in_v1=$((N_ALL-N_NIV))"
    for b in gw_pseudo_v27 gw_pseudo_v43 gw_pseudo_v48 gw_pseudo_ensembl gw_cds; do [ -s "$ANN/$b.bed" ] || { echo "missing $ANN/$b.bed"; exit 1; }; done
    if [ ! -s "$LREF/gencode_2way.bed" ]; then
        echo "[corroborate] building the GENCODE 2-way consensus pseudogene BED ..."
        awk -F'\t' '$1 !~ /^#/ && ($3=="gene"||$3=="transcript"){ s=$4-1; if(s<0)s=0; print $1"\t"s"\t"$5"\t2way\t.\t"$7 }' \
            "$REF/gencode.v48.2wayconspseudos.gtf" | sort -k1,1 -k2,2n -u > "$LREF/gencode_2way.bed"
        echo "[corroborate]   $(wc -l < "$LREF/gencode_2way.bed") features"
    fi
    for SET in not_in_v1 all; do
        A="$OUT/not_in_v1.bed"; [ "$SET" = all ] && A="$OUT/candidates.sorted.bed"
        D="$OUT/flags_$SET"
        flag "$ANN/gw_pseudo_v27.bed"     gencode_v27  "$A" "$D"
        flag "$ANN/gw_pseudo_v43.bed"     gencode_v43  "$A" "$D"
        flag "$ANN/gw_pseudo_v48.bed"     gencode_v48  "$A" "$D"
        flag "$LREF/gencode_2way.bed"     gencode_2way "$A" "$D"
        flag "$ANN/gw_pseudo_ensembl.bed" ensembl114   "$A" "$D"
        flag "$ANN/gw_cds.bed"            cds_overlap  "$A" "$D"
        cat "$D"/{gencode_v27,gencode_v43,gencode_v48,gencode_2way,ensembl114}.candids.txt | sort -u > "$D/any_pseudo.candids.txt"
        echo "[corroborate] any_pseudo ($SET): $(wc -l < "$D/any_pseudo.candids.txt")"
    done
    echo "[corroborate] DONE" ;;
rmsk)
    GZ=$LREF/rmsk.txt.gz; BED=$LREF/rmsk.hg38.genome.bed
    PRE=${Pseudopipe_rescue_INPUTS:-/nonexistent}/reference/rmsk     # pre-downloaded by downloadInputs.sh
    mkdir -p "$LREF"
    if [ ! -s "$BED" ] && [ -s "$PRE/rmsk.hg38.genome.bed" ]; then ln -sfn "$(readlink -f "$PRE/rmsk.hg38.genome.bed")" "$BED"; echo "[rmsk] using the pre-built BED $PRE/rmsk.hg38.genome.bed"; fi
    if [ ! -s "$BED" ]; then
        [ -s "$GZ" ] || { [ -s "$PRE/rmsk.txt.gz" ] && cp -p "$PRE/rmsk.txt.gz" "$GZ"; }
        [ -s "$GZ" ] || wget -q -O "$GZ" "http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz"
        gzip -t "$GZ" || { echo "[rmsk] corrupt download"; exit 1; }
        echo "[rmsk] rmsk.txt.gz: $(stat -c %s "$GZ") bytes, md5 $(md5sum "$GZ" | cut -d' ' -f1)"
        zcat "$GZ" | awk -F'\t' -v OFS='\t' '$6 ~ /^chr([0-9]+|[XYM])$/ {print $6,$7,$8,$12"|"$13"|"$11,".",$10}' \
            | sort -k1,1 -k2,2n > "$BED.tmp" && mv "$BED.tmp" "$BED"
        echo "[rmsk] cached $BED ($(wc -l < "$BED") intervals, md5 $(md5sum "$BED" | cut -d' ' -f1))"
    else
        echo "[rmsk] reuse $BED ($(wc -l < "$BED") intervals)"
    fi
    echo "[rmsk] tab-separated check: $(head -1 "$BED" | awk -F'\t' '{print NF}') fields on line 1" ;;
filter)
    RESC="$OUT/rescue_candidates.tsv"; CANDBED="$OUT/candidates.bed"; RMSK="$LREF/rmsk.hg38.genome.bed"
    [[ -s "$RESC" ]] || { echo "ERROR: missing $RESC" >&2; exit 1; }
    [[ -s "$CANDBED" ]] || { echo "ERROR: missing $CANDBED" >&2; exit 1; }
    [[ -s "$RMSK" ]] || { echo "ERROR: missing $RMSK" >&2; exit 1; }
    if ! command -v bedtools >/dev/null 2>&1; then set +u; module load miniconda 2>/dev/null || true; [ -n "${ENV_SETUP:-}" ] && source "$ENV_SETUP"; conda activate "${CONDA_ENV:-pseudopipe_rescue}" 2>/dev/null || true; set -u; fi
    command -v bedtools >/dev/null 2>&1 || { echo "ERROR: bedtools not found (need pseudopipe_rescue)" >&2; exit 1; }
    REPCOV="$OUT/_repeat_coverage.tsv"
    echo "[filter] computing repeat coverage for all $(wc -l < "$CANDBED") candidates (bedtools coverage vs rmsk) ..."
    sort -k1,1 -k2,2n "$CANDBED" > "$OUT/_cand.sorted.bed"
    bedtools coverage -a "$OUT/_cand.sorted.bed" -b "$RMSK" | awk -F'\t' -v OFS='\t' '{ print $4, $(NF) }' > "$REPCOV"   # cand_id, frac
    rm -f "$OUT/_cand.sorted.bed"
    echo "[filter] cached $REPCOV ($(wc -l < "$REPCOV") rows)"
    PASS="$OUT/frontend_pass.tsv"; FUNNEL="$OUT/frontend_funnel.tsv"
    awk -F'\t' -v OFS='\t' -v PASS="$PASS" -v FUNNEL="$FUNNEL" '
  FNR==NR { frac[$1]=$2; next }                                  # repcov
  FNR==1  { print $0, "repeat_overlap_frac", "repeat_clean" > PASS; next }
  {
    f  = ($1 in frac) ? frac[$1]+0 : 0
    rc = (f < 0.5) ? 1 : 0
    tot++
    if ($19==0) { v1++
      if (rc==1) { rm++
        if ($26==0) { cds++; print $0, f, rc > PASS }
      }
    }
  }
  END {
    print "stage","filter","count"                                   > FUNNEL
    print "0_all","all pipeline candidates",                tot      > FUNNEL
    print "1_v1","not-in-v1 (in_v1==0)",                     v1       > FUNNEL
    print "2_repeat","+ RepeatMasker-clean (frac<0.5)",      rm       > FUNNEL
    print "3_cds","+ no protein_coding CDS (cds_overlap==0)", cds     > FUNNEL
    printf "[filter] funnel: all=%d  v1=%d  repeat_clean=%d  +noCDS(frontend_pass)=%d\n", tot, v1, rm, cds > "/dev/stderr"
  }
' "$REPCOV" "$RESC"
    echo "[filter] wrote $PASS ($(($(wc -l < "$PASS")-1)) survivors) and $FUNNEL"
    count_per_chromosome "$PASS" "[filter] frontend_pass per chromosome: "
    echo "[filter] DONE." ;;
poold)
    PASS="$OUT/frontend_pass.tsv"; POOL="$OUT/poolD.tsv"
    awk -F'\t' 'NR==1 || $9+0 < 0.70' "$PASS" > "$POOL"
    echo "[poolD] $(($(wc -l < "$POOL")-1)) pool-D candidates -> $POOL"
    count_per_chromosome "$POOL" "[poolD] per chromosome: " ;;
*)  echo "usage: $0 <corroborate|rmsk|filter|poold> <OUT_DIR>" >&2; exit 1 ;;
esac
