#!/usr/bin/env bash
# Step 4 -- index the references, build the annotation BEDs, check every tool and input (PseudoPipe 2.0: processEnsemblFiles.sh).
#   processInputs.sh [--chr "21 X"] [--rebuild-beds] [--no-structure]
# --no-structure: ColabFold / GPU / Foldseek-DB checks become warnings (sequence stages only).
set -eo pipefail
: "${Pseudopipe_rescue_HOME:?source bin/env.sh first}"; : "${Pseudopipe_rescue_INPUTS:?}"
CHRS=""; REBUILD=0; STRUCT=1
while [ $# -gt 0 ]; do case "$1" in --chr) CHRS="$2"; shift 2;; --rebuild-beds) REBUILD=1; shift;; --no-structure) STRUCT=0; shift;; *) echo "unknown option $1" >&2; exit 2;; esac; done
REF=$Pseudopipe_rescue_INPUTS/reference/Human; CHRD=$REF/chromosomes
command -v samtools >/dev/null || { echo "[process] samtools not on PATH -- activate the conda env ($CONDA_ENV) first" >&2; exit 1; }
# ---- 1. FASTA indices (the chain reads the .fai; prepare_rescue_run.py config --check expects them)
[ -s "$REF/Homo_sapiens.GRCh38.pep.all.fa.fai" ] || { samtools faidx "$REF/Homo_sapiens.GRCh38.pep.all.fa"; echo "[process] faidx proteome"; }
for f in "$CHRD"/Homo_sapiens.GRCh38.dna.chromosome.*.fa; do [ -e "$f" ] || continue; [ -s "$f.fai" ] || { samtools faidx "$f"; echo "[process] faidx $(basename "$f")"; }; done
# ---- 2. annotation BEDs (gw_pseudo_v27/v43/v48/ensembl, gw_cds, gw_allgenes)
if [ "$REBUILD" = 1 ]; then rm -f "$Pseudopipe_rescue_ANNOTATION_BEDS"/gw_*.bed "$Pseudopipe_rescue_ANNOTATION_BEDS"/ANNOTATION_BEDS_ARE_SLICES.txt; fi
bash "$Pseudopipe_rescue_HOME/ext/helpers/build_annotation_beds.sh"
# ---- 3. preflight
BAD=0; WARN=0
ok ()   { printf "  [ok]      %s\n" "$1"; }
miss () { printf "  [MISSING] %s\n" "$1"; BAD=$((BAD+1)); }
warn () { printf "  [warn]    %s\n" "$1"; WARN=$((WARN+1)); }
tool () { if command -v "$1" >/dev/null 2>&1; then ok "$1 $(${2:-true} 2>/dev/null | head -1)"; else miss "$1 (not on PATH; conda env $CONDA_ENV)"; fi; }
echo "[process] tools"
tool mmseqs "mmseqs version"; tool tfasty36; tool ssearch36; tool genewise; tool foldseek "foldseek version"; tool bedtools "bedtools --version"; tool samtools; tool wget
python3 - <<'PY' && ok "python3 + biopython + tqdm" || miss "python3 with biopython and tqdm"
import Bio, tqdm
PY
[ -d "${WISECONFIGDIR:-/nonexistent}" ] && ok "WISECONFIGDIR=$WISECONFIGDIR" || miss "WISECONFIGDIR ($WISECONFIGDIR): set it in config/cluster.env (conda env share/wise2/wisecfg)"
for t in sbatch squeue sacct; do command -v $t >/dev/null && ok "$t" || miss "$t (SLURM with accounting is required)"; done
if [ "$STRUCT" = 1 ]; then
  if [ -n "${COLABFOLD_PY:-}" ] && [ -x "$COLABFOLD_PY" ] && "$COLABFOLD_PY" -c "import colabfold" 2>/dev/null; then ok "ColabFold python $COLABFOLD_PY"; else miss "ColabFold 1.5.5 python (COLABFOLD_PY=${COLABFOLD_PY:-unset}; config/cluster.env)"; fi
  [ -d "${COLABFOLD_DATA:-/nonexistent}/params" ] && ok "AlphaFold2 params in $COLABFOLD_DATA/params" || miss "AlphaFold2-ptm params dir (COLABFOLD_DATA/params)"
  for db in cath50 pdb afdb_swissprot; do [ -f "$Pseudopipe_rescue_FOLDSEEK_DBS/$db.dbtype" ] && ok "foldseek db $db $(tr '\n' ' ' < "$Pseudopipe_rescue_FOLDSEEK_DBS/$db.version" 2>/dev/null)" || miss "foldseek db $db ($Pseudopipe_rescue_FOLDSEEK_DBS; downloadInputs.sh)"; done
else
  warn "structure checks skipped (--no-structure)"
fi
echo "[process] inputs"
req () { [ -s "$1" ] && ok "$1" || miss "$1 ($2)"; }
req "$REF/Homo_sapiens.GRCh38.pep.all.fa" "downloadInputs.sh"
req "$REF/gencode.v48.annotation.gtf" "downloadInputs.sh"
req "$REF/gencode.v48.2wayconspseudos.gtf" "downloadInputs.sh"
req "$Pseudopipe_rescue_INPUTS/pseudopipe/Homo_sapiens.GRCh38.pgene.txt" "downloadInputs.sh installs it from data/pseudopipe/ or from --v1-calls FILE (data/README.md)"
req "$Pseudopipe_rescue_INPUTS/pseudopipe/ppipe_exons_hits.bed" "lab-internal TBLASTN hits: --example installs the chr21 slice, or ext/helpers/convert_tblastn_hits.py"
[ -s "$Pseudopipe_rescue_INPUTS/reference/uniprot_sprot.fasta" ] && ok "uniprot_sprot.fasta" || warn "uniprot_sprot.fasta absent (report.py positives needs it; downloadInputs.sh)"
for b in gw_pseudo_v48 gw_cds gw_allgenes; do req "$Pseudopipe_rescue_ANNOTATION_BEDS/$b.bed" "ext/helpers/build_annotation_beds.sh"; done
for b in gw_pseudo_v27 gw_pseudo_v43 gw_pseudo_ensembl; do   # report-only labels: may be EMPTY when their GTFs were not downloaded
  if [ -s "$Pseudopipe_rescue_ANNOTATION_BEDS/$b.bed" ]; then ok "$Pseudopipe_rescue_ANNOTATION_BEDS/$b.bed"; elif [ -f "$Pseudopipe_rescue_ANNOTATION_BEDS/$b.bed" ]; then warn "$b.bed is empty: report-only label (GTF not downloaded; downloadInputs.sh --with-report-gtfs, then processInputs.sh --rebuild-beds)"; else miss "$Pseudopipe_rescue_ANNOTATION_BEDS/$b.bed (ext/helpers/build_annotation_beds.sh)"; fi
done
[ -f "$Pseudopipe_rescue_ANNOTATION_BEDS/ANNOTATION_BEDS_ARE_SLICES.txt" ] && warn "annotation BEDs are chr21 slices (example mode)"
for c in $CHRS; do
  req "$CHRD/Homo_sapiens.GRCh38.dna_sm.chromosome.$c.fa" "downloadInputs.sh --chr $c"
  req "$CHRD/Homo_sapiens.GRCh38.dna.chromosome.$c.fa" "downloadInputs.sh --chr $c"
done
{ [ -s "$Pseudopipe_rescue_INPUTS/reference/rmsk/rmsk.hg38.genome.bed" ] || [ -s "$Pseudopipe_rescue_INPUTS/reference/rmsk/rmsk.txt.gz" ]; } && ok "RepeatMasker table" || warn "RepeatMasker table absent: filter_candidates.sh rmsk will download rmsk.txt.gz at front-end time"
# ---- 4. config checks (only once the rescue folder exists)
if [ -s "$Pseudopipe_rescue_PANEL_OUT/rescue.config" ]; then
  echo "[process] rescue folder configs"
  RESCUE_CHR=$(awk '/^CHROMOSOMES=/{gsub(/"/,"",$0); split($0,a,"="); split(a[2],b," "); print b[1]}' "$Pseudopipe_rescue_PANEL_OUT/scope.config") python3 "$Pseudopipe_rescue_PANEL_OUT/scripts/prepare_rescue_run.py" config --check | grep -E '^\[(scope|rescue)\] |\[(MISSING|FORBIDDEN)\]' || warn "prepare_rescue_run.py config --check reported problems (expected before the seed search + stages 0-6, the TFASTY stage and the front end have produced their outputs)"
else
  echo "[process] (rescue folder not created yet: config checks run after runRescuePanel.sh init)"
fi
echo "[process] $BAD missing, $WARN warnings"
[ "$BAD" -eq 0 ]
