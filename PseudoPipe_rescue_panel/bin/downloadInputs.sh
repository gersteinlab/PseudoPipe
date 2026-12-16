#!/usr/bin/env bash
# Step 3 -- fetch the public inputs into <run folder>/input/..., install the PseudoPipe v1 call set (the copy of record in data/pseudopipe/,
# or your own run with --v1-calls FILE) and, with --example, the chr21 example bundle (release asset example_chr21.tar.gz). Re-runnable.
#   downloadInputs.sh (--chr "21 X" | --all) [--example [--example-from DIR | --example-url URL]] [--v1-calls FILE]
#                     [--with-report-gtfs] [--skip-foldseek] [--skip-sprot] [--threads N]
# The bundle URL defaults to the release named in RELEASE_URL (data/README.md).
# --example installs the chr21 slices of the GENCODE v48 GTFs, the annotation BEDs, the RepeatMasker BED and the
# PseudoPipe-v1 TBLASTN hit table (lab-internal; see data/README.md) -- enough for a chr21 run without the 1.7 GB GTF.
# --with-report-gtfs also fetches GENCODE v27, v43 and the Ensembl 114 GTF (report-only annotation labels; 4.4 GB).
set -eo pipefail
: "${Pseudopipe_rescue_HOME:?source bin/env.sh <run folder> first}"; : "${Pseudopipe_rescue_INPUTS:?}"
RELEASE="${RELEASE_URL:-https://github.com/xyu67/Pseudopipe_rescue_panel/releases/download/v1.0-rc1}"
CHRS=""; EXAMPLE=0; FORCE_BUNDLE=0; EXFROM=""; EXURL="${EXAMPLE_URL:-$RELEASE/example_chr21.tar.gz}"; V1FILE=""; REPORT=0; FOLDSEEK=1; SPROT=1; THREADS=${SLURM_CPUS_PER_TASK:-4}
while [ $# -gt 0 ]; do case "$1" in
  --chr) CHRS="$2"; shift 2;;  --all) CHRS="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y"; shift;;
  --example) EXAMPLE=1; shift;;  --example-from) EXFROM="$2"; EXAMPLE=1; shift 2;;  --force-bundle) FORCE_BUNDLE=1; shift;;  --example-url) EXURL="$2"; EXAMPLE=1; shift 2;;
  --v1-calls) V1FILE="$2"; shift 2;;
  --with-report-gtfs) REPORT=1; shift;;  --skip-foldseek) FOLDSEEK=0; shift;;  --skip-sprot) SPROT=0; shift;;
  --threads) THREADS=$2; shift 2;;  -h|--help) sed -n '2,9p' "$0"; exit 0;;  *) echo "[download] unknown option $1" >&2; exit 2;;
esac; done
[ -n "$CHRS" ] || { echo "[download] give --chr \"21\" or --all" >&2; exit 2; }
REF=$Pseudopipe_rescue_INPUTS/reference/Human; CHRD=$REF/chromosomes; RMSKD=$Pseudopipe_rescue_INPUTS/reference/rmsk
ANN=$Pseudopipe_rescue_INPUTS/annotation_beds; PPO=$Pseudopipe_rescue_INPUTS/pseudopipe; DBD=$Pseudopipe_rescue_INPUTS/foldseek_dbs
mkdir -p "$CHRD" "$RMSKD" "$ANN" "$PPO" "$DBD"
ENS=https://ftp.ensembl.org/pub/release-114; GEN=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human
fetch () {   # fetch <url> <dest>: resumable; gunzips when the url ends in .gz and <dest> does not
  local url=$1 dest=$2 tmp
  if [ -s "$dest" ]; then echo "[download] SKIP $(basename "$dest") (present)"; return 0; fi
  case "$url" in *.gz) case "$dest" in *.gz) tmp="$dest";; *) tmp="$dest.gz";; esac;; *) tmp="$dest";; esac
  echo "[download] GET $url"
  wget -c -q -O "$tmp.part" "$url" || { echo "[download] FAILED $url" >&2; return 1; }
  mv "$tmp.part" "$tmp"
  [ "$tmp" = "$dest" ] || gunzip -f "$tmp"
  echo "[download] DONE $(du -h "$dest" | cut -f1) $dest"
}
md5note () {  # md5note <file> <md5 of the production copy>
  [ -s "$1" ] || return 0
  local have; have=$(md5sum "$1" | cut -d' ' -f1)
  if [ "$have" = "$2" ]; then echo "[download] md5 OK $(basename "$1")"
  else echo "[download] NOTE md5 of $(basename "$1") = $have; the production copy was $2 (upstream re-packaging or a newer build; counts may differ)"; fi
}
# ---- 0. the example bundle (release asset or a local copy) is fetched first so its production inputs can be installed below
if [ "$EXAMPLE" = 1 ] && [ -z "$EXFROM" ]; then
  BDIR=$Pseudopipe_rescue_INPUTS/example_chr21; mkdir -p "$BDIR"
  if [ ! -s "$BDIR/MD5SUMS.txt" ]; then fetch "$EXURL" "$BDIR/bundle.tar.gz" && tar -xzf "$BDIR/bundle.tar.gz" -C "$BDIR" --strip-components=1 && rm -f "$BDIR/bundle.tar.gz"; fi
fi
# ---- 1. Ensembl 114 proteome (the MMseqs2 query set AND the parent pool: always the whole proteome).
# Ensembl re-published its release-114 pep.all file after the production download (2026-12 copy: 123,887 records vs 123,845;
# 141 ids added, 99 dropped, 777 headers re-typed). The example bundle carries the production copy so the chr21 example reproduces
# the record exactly; without --example the current Ensembl file is fetched and the md5 note below says whether it differs.
if [ "$EXAMPLE" = 1 ] && [ ! -s "$REF/Homo_sapiens.GRCh38.pep.all.fa" ]; then
  PB=""; [ -n "$EXFROM" ] && PB="$EXFROM/Homo_sapiens.GRCh38.pep.all.production.fa.gz"; [ -z "$PB" ] && PB="$Pseudopipe_rescue_INPUTS/example_chr21/Homo_sapiens.GRCh38.pep.all.production.fa.gz"
  if [ -s "$PB" ]; then gunzip -c "$PB" > "$REF/Homo_sapiens.GRCh38.pep.all.fa"; echo "[download] installed the production copy of the Ensembl 114 proteome from the example bundle"; fi
fi
fetch "$ENS/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz" "$REF/Homo_sapiens.GRCh38.pep.all.fa"
md5note "$REF/Homo_sapiens.GRCh38.pep.all.fa" 7c296382bb63a09bb02f3da310bce974
# ---- 2. chromosomes: soft-masked (seed search) and unmasked (stages 6/12, GeneWise windows, OD-18)
for c in $CHRS; do
  fetch "$ENS/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.chromosome.$c.fa.gz" "$CHRD/Homo_sapiens.GRCh38.dna_sm.chromosome.$c.fa"
  fetch "$ENS/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.$c.fa.gz"    "$CHRD/Homo_sapiens.GRCh38.dna.chromosome.$c.fa"
done
md5note "$CHRD/Homo_sapiens.GRCh38.dna_sm.chromosome.21.fa" d2e160700d55d211345551d7086fac6e
md5note "$CHRD/Homo_sapiens.GRCh38.dna.chromosome.21.fa"    e5949317dd94da24eee7c3b9586460d1
# ---- 3. the chr21 example bundle (installed BEFORE the GENCODE fetch so the slices take the GTF's place)
if [ "$EXAMPLE" = 1 ]; then
  if [ -n "$EXFROM" ]; then BDIR=$EXFROM; else BDIR=$Pseudopipe_rescue_INPUTS/example_chr21; fi
  if (cd "$BDIR" && md5sum -c --quiet MD5SUMS.txt); then echo "[download] example bundle md5 OK ($BDIR)"; else echo "[download] ERROR example bundle md5 mismatch in $BDIR -- nothing from it is installed (re-download the release asset; --force-bundle overrides)" >&2; [ "$FORCE_BUNDLE" = 1 ] || exit 1; fi
  cp -n "$BDIR/ppipe_exons_hits.chr21.bed" "$PPO/ppipe_exons_hits.bed" && echo "[download] installed TBLASTN chr21 slice -> $PPO/ppipe_exons_hits.bed (lab-internal input; chr21 only)" || true
  for g in gencode.v48.annotation gencode.v48.2wayconspseudos; do
    [ -s "$REF/$g.gtf" ] || { cp "$BDIR/$g.chr21.gtf" "$REF/$g.gtf"; echo "[download] installed $g chr21 slice as $REF/$g.gtf"; }
  done
  for b in gw_pseudo_v27 gw_pseudo_v43 gw_pseudo_v48 gw_pseudo_ensembl gw_cds gw_allgenes; do
    [ -s "$ANN/$b.bed" ] || cp "$BDIR/$b.chr21.bed" "$ANN/$b.bed"
  done
  echo "chr21 slices installed by downloadInputs.sh --example on $(date -Is); rebuild from full GTFs with processInputs.sh --rebuild-beds" > "$ANN/ANNOTATION_BEDS_ARE_SLICES.txt"
  [ -s "$RMSKD/rmsk.hg38.genome.bed" ] || { cp "$BDIR/rmsk.hg38.chr21.bed" "$RMSKD/rmsk.hg38.genome.bed"; echo "chr21 slice (downloadInputs.sh --example)" > "$RMSKD/RMSK_IS_SLICE.txt"; }
  mkdir -p "$Pseudopipe_rescue_INPUTS/example_chr21"; cp -n "$BDIR/cds_protein_coding_chr21.bed" "$Pseudopipe_rescue_INPUTS/example_chr21/" 2>/dev/null || true
  [ -d "$Pseudopipe_rescue_INPUTS/example_chr21/expected_chr21" ] || cp -r "$BDIR/expected_chr21" "$Pseudopipe_rescue_INPUTS/example_chr21/"   # the production chr21 record (genResults.sh --compare)
  echo "[download] example bundle installed (GTF/BED/RepeatMasker chr21 slices, TBLASTN chr21 slice)"
fi
# ---- 4. GENCODE v48 (the stage-2 exon mask, the CDS filter, the v48 labels) + the 2-way consensus pseudogenes
fetch "$GEN/release_48/gencode.v48.annotation.gtf.gz"        "$REF/gencode.v48.annotation.gtf"
fetch "$GEN/release_48/gencode.v48.2wayconspseudos.gtf.gz"   "$REF/gencode.v48.2wayconspseudos.gtf"
[ "$EXAMPLE" = 1 ] && [ -f "$ANN/ANNOTATION_BEDS_ARE_SLICES.txt" ] || md5note "$REF/gencode.v48.2wayconspseudos.gtf" 4add1ff88b0071c8e5f18ce44898c019   # the slice has its own md5
# ---- 5. report-only annotation sources (labels gencode_v27 / gencode_v43 / ensembl114)
if [ "$REPORT" = 1 ]; then
  fetch "$GEN/release_27/gencode.v27.annotation.gtf.gz" "$REF/gencode.v27.annotation.gtf"
  fetch "$GEN/release_43/gencode.v43.annotation.gtf.gz" "$REF/gencode.v43.annotation.gtf"
  fetch "$ENS/gtf/homo_sapiens/Homo_sapiens.GRCh38.114.gtf.gz" "$REF/Homo_sapiens.GRCh38.114.gtf"
fi
# ---- 6. UCSC RepeatMasker table (the repeat filter; unversioned upstream -> the production md5 is recorded)
if [ ! -s "$RMSKD/rmsk.hg38.genome.bed" ]; then
  fetch "http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz" "$RMSKD/rmsk.txt.gz"
  md5note "$RMSKD/rmsk.txt.gz" b2e108b535550ba9e3cf83c77417380f
fi
# ---- 7. UniProt Swiss-Prot (reporting: gene names of Foldseek hits)
[ "$SPROT" = 1 ] && fetch "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz" "$Pseudopipe_rescue_INPUTS/reference/uniprot_sprot.fasta"
# ---- 8. the PseudoPipe v1 call set (= the not-in-v1 universe). Default: the copy in this repository that the results of record were
#         built on (data/pseudopipe/, data/README.md); --v1-calls FILE installs your own PseudoPipe run instead (pgene.txt format).
V1SRC="${V1FILE:-$Pseudopipe_rescue_HOME/data/pseudopipe/Homo_sapiens.GRCh38.pgene.PseudoPipe-v1.2025-10-06.txt}"
[ -s "$V1SRC" ] || { echo "[download] v1 call set not found: $V1SRC" >&2; exit 1; }
V1DST=$PPO/Homo_sapiens.GRCh38.pgene.txt
if [ -s "$V1DST" ]; then echo "[download] SKIP v1 call set (present: $V1DST; remove it to install another set)"
else cp "$V1SRC" "$V1DST"; echo "[download] installed v1 call set $(basename "$V1SRC") -> $V1DST ($(grep -vc '^#' "$V1DST") calls)"; fi
if [ -n "$V1FILE" ]; then echo "[download] NOTE a user-supplied v1 call set defines its own not-in-v1 universe: counts will differ from the chr21 record by design"
else md5note "$V1DST" b0f5afd39a4cec45f7cc1fd2f7112c5c; fi
# ---- 9. Foldseek databases (CATH50, PDB, AFDB/Swiss-Prot; ~9 GB; needs foldseek on PATH and ~20 GB RAM)
if [ "$FOLDSEEK" = 1 ]; then
  command -v foldseek >/dev/null || { echo "[download] foldseek not on PATH (activate $CONDA_ENV) -- rerun, or use --skip-foldseek" >&2; exit 1; }
  for pair in CATH50:cath50 PDB:pdb Alphafold/Swiss-Prot:afdb_swissprot; do
    reg=${pair%%:*}; out=${pair##*:}
    if [ -f "$DBD/$out.dbtype" ]; then echo "[download] SKIP foldseek db $out (present)"; continue; fi
    echo "[download] foldseek databases $reg -> $DBD/$out"
    foldseek databases "$reg" "$DBD/$out" "$DBD/tmp_$out" --threads "$THREADS" && rm -rf "$DBD/tmp_$out"
  done
  for out in cath50 pdb afdb_swissprot; do [ -f "$DBD/$out.version" ] && echo "[download] $out.version: $(tr '\n' ' ' < "$DBD/$out.version")"; done
fi
echo "[download] done. Next: processInputs.sh"
