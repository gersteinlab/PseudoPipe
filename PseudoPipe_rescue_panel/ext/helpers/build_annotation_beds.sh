#!/usr/bin/env bash
# Annotation BEDs for the front end, the report tables and the sequence-rescue panel, built from the genome-wide GTFs that
# downloadInputs.sh fetched (bin/processInputs.sh runs this). Writes into $Pseudopipe_rescue_ANNOTATION_BEDS (the gw_*.bed names are the
# input names the front end and report.py read); existing files are reused.
#   gw_pseudo_v48.bed / gw_cds.bed / gw_allgenes.bed  : from gencode.v48.annotation.gtf (REQUIRED)
#   gw_pseudo_v27.bed / gw_pseudo_v43.bed / gw_pseudo_ensembl.bed : report-only labels; when the GTF is absent an EMPTY
#   bed is written with a warning so the front end can run (the labels gencode_v27 / gencode_v43 / ensembl114 are then 0)
set -eo pipefail
REF=${Pseudopipe_rescue_REF_DIR:?source bin/env.sh first}
ANN=${Pseudopipe_rescue_ANNOTATION_BEDS:?source bin/env.sh first}
mkdir -p "$ANN"
gencode_pseudogene_bed () {  # $1 gtf  $2 out  (chr-prefixed already)
    [ -s "$2" ] && { echo "[ann] reuse $2"; return; }
    if [ ! -s "$1" ]; then : > "$2"; echo "[ann] WARNING $(basename "$1") absent -> EMPTY $(basename "$2") (report-only label; downloadInputs.sh --with-report-gtfs to fill it)"; return; fi
    echo "[ann] building $2 ..."
    awk -F'\t' '$3=="gene" && /pseudogene/ {
        match($9,/gene_id "[^"]*"/);   gi=substr($9,RSTART,RLENGTH); gsub(/gene_id "|"/,"",gi);
        match($9,/gene_name "[^"]*"/); gn=substr($9,RSTART,RLENGTH); gsub(/gene_name "|"/,"",gn);
        match($9,/gene_type "[^"]*pseudogene"/); bt=substr($9,RSTART,RLENGTH); gsub(/gene_type "|"/,"",bt);
        if(bt!=""){ s=$4-1; if(s<0)s=0; print $1"\t"s"\t"$5"\t"gi"|"gn"|"bt"\t.\t"$7 } }' "$1" \
        | sort -k1,1 -k2,2n > "$2"
    echo "[ann]   $(wc -l < "$2") pseudogene genes"
}
[ -s "$REF/gencode.v48.annotation.gtf" ] || { echo "[ann] ERROR: $REF/gencode.v48.annotation.gtf is required (downloadInputs.sh)" >&2; exit 1; }
gencode_pseudogene_bed "$REF/gencode.v27.annotation.gtf" "$ANN/gw_pseudo_v27.bed"
gencode_pseudogene_bed "$REF/gencode.v43.annotation.gtf" "$ANN/gw_pseudo_v43.bed"
gencode_pseudogene_bed "$REF/gencode.v48.annotation.gtf" "$ANN/gw_pseudo_v48.bed"
# Ensembl 114 (no chr prefix -> add)
if [ ! -s "$ANN/gw_pseudo_ensembl.bed" ]; then
  if [ -s "$REF/Homo_sapiens.GRCh38.114.gtf" ]; then
    echo "[ann] building Ensembl114 genome-wide ..."
    awk -F'\t' '$3=="gene" && /pseudogene/ {
        match($9,/gene_id "[^"]*"/);        gi=substr($9,RSTART,RLENGTH); gsub(/gene_id "|"/,"",gi);
        match($9,/gene_name "[^"]*"/);      gn=substr($9,RSTART,RLENGTH); gsub(/gene_name "|"/,"",gn);
        match($9,/gene_biotype "[^"]*pseudogene"/); bt=substr($9,RSTART,RLENGTH); gsub(/gene_biotype "|"/,"",bt);
        if(bt!=""){ s=$4-1; if(s<0)s=0; print "chr"$1"\t"s"\t"$5"\t"gi"|"gn"|"bt"\t.\t"$7 } }' \
        "$REF/Homo_sapiens.GRCh38.114.gtf" | sort -k1,1 -k2,2n > "$ANN/gw_pseudo_ensembl.bed"
    echo "[ann]   $(wc -l < "$ANN/gw_pseudo_ensembl.bed") pseudogene genes"
  else
    : > "$ANN/gw_pseudo_ensembl.bed"; echo "[ann] WARNING Homo_sapiens.GRCh38.114.gtf absent -> EMPTY gw_pseudo_ensembl.bed (report-only label)"
  fi
fi
# protein_coding CDS, genome-wide (the front end's hard CDS filter)
if [ ! -s "$ANN/gw_cds.bed" ]; then
    echo "[ann] building genome-wide protein_coding CDS ..."
    awk -F'\t' '$3=="CDS" && /gene_type "protein_coding"/{ s=$4-1; if(s<0)s=0; print $1"\t"s"\t"$5 }' \
        "$REF/gencode.v48.annotation.gtf" | sort -k1,1 -k2,2n > "$ANN/gw_cds.bed"
    echo "[ann]   $(wc -l < "$ANN/gw_cds.bed") CDS"
fi
# all GENCODE v48 genes with their gene_type (the sequence-rescue panel's genomic_context labels; report.py seq-rescue)
if [ ! -s "$ANN/gw_allgenes.bed" ]; then
    echo "[ann] building gw_allgenes.bed ..."
    awk -F'\t' '$3=="gene" { match($9,/gene_type "[^"]*"/); bt=substr($9,RSTART,RLENGTH); gsub(/gene_type "|"/,"",bt);
        s=$4-1; if(s<0)s=0; print $1"\t"s"\t"$5"\t"bt"\t.\t"$7 }' "$REF/gencode.v48.annotation.gtf" | sort -k1,1 -k2,2n > "$ANN/gw_allgenes.bed"
    echo "[ann]   $(wc -l < "$ANN/gw_allgenes.bed") genes"
fi
echo "[ann] DONE ($ANN)"
