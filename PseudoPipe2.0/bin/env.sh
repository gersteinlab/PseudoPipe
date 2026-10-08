#!/bin/bash
# PseudoPipe 2026 Environment Setup

if [ $# -lt 2 ]; then
    echo "Usage: source env.sh [input_dir] [output_dir]"
    return 0 2>/dev/null || return
fi

export inputDir=$(realpath "$1")
export outputDir=$(realpath "$2")

# Downloaded data configuration 
export ChromosomeFastaTemplate=${inputDir}/dna/Homo_sapiens.GRCh38.dna.chromosome.%s.fa
export ProteinQueryFile=${inputDir}/pep/Homo_sapiens.GRCh38.pep.all.fa

# Pseudopipe core configuration 
export PSEUDOPIPE_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")/../" && pwd)
export PATH="${PSEUDOPIPE_HOME}/bin:${PSEUDOPIPE_HOME}/core:${PSEUDOPIPE_HOME}/ext:${PSEUDOPIPE_HOME}/dependencies/ncbi-blast-2.16.0+/bin:$PATH"

# Pseudopipe configuration
export pseudopipe=${PSEUDOPIPE_HOME}/core/runScripts.py
export genPgeneResult=${PSEUDOPIPE_HOME}/ext/genPgeneResult.sh
export genFullAln=${PSEUDOPIPE_HOME}/ext/genFullAln.sh
export fastaSplitter=${PSEUDOPIPE_HOME}/ext/splitFasta.py
export sqDedicated=${PSEUDOPIPE_HOME}/ext/sqDedicated.py
export sqDummy=${PSEUDOPIPE_HOME}/ext/sqDummy.py
export extractExLoc=${PSEUDOPIPE_HOME}/core/extractKPExonLocations-April2025.py
# Annotation may be a GTF/GFF3 file or the Ensembl MySQL dump tables;
# processEnsemblFiles.sh picks the extractor from what the input dir holds.
export extractGffExLoc=${PSEUDOPIPE_HOME}/core/extractGffExonLocations.py

# Python configuration
export pythonExec=$(which python3)

# Alignment tools configuration
export PATH=${PSEUDOPIPE_HOME}/dependencies/ncbi-blast-2.16.0+/bin:$PATH
export makeblastdb=${PSEUDOPIPE_HOME}/dependencies/ncbi-blast-2.16.0+/bin/makeblastdb
export blastExec=${PSEUDOPIPE_HOME}/dependencies/ncbi-blast-2.16.0+/bin/tblastn
export fastaExec=${PSEUDOPIPE_HOME}/dependencies/fasta-35.1.5/tfasty35



# Run/data configuration 
export PP_STRAND=${PP_STRAND:-M} 
export BlastoutSortedTemplate=${outputDir}/blast/processed/%s_${PP_STRAND}_blastHits.sorted
# processEnsemblFiles.sh records the mask template it actually produced in
# <input dir>/<dir name>.conf -- mysql/chr%s_exLocs for Ensembl dump tables,
# gff/chr%s_exLocs or gff/%s_exLocs for a GTF/GFF3 annotation (the latter when
# the assembly's sequence names already start with "chr"). Prefer that record,
# and fall back to whichever annotation directory is present.
jobConf="${inputDir}/$(basename "${inputDir}").conf"
if [ -f "$jobConf" ] && grep -q '^exons:' "$jobConf"; then
    export ExonMaskTemplate=$(grep '^exons:' "$jobConf" | cut -d: -f2-)
elif [ -d "${inputDir}/gff" ]; then
    export ExonMaskTemplate=${inputDir}/gff/chr%s_exLocs
else
    export ExonMaskTemplate=${inputDir}/mysql/chr%s_exLocs
fi
export ExonMaskFields='2 3'
export FastaProgram=${PSEUDOPIPE_HOME}/dependencies/fasta-35.1.5/tfasty35

# Executable scripts configuration 
export downloadEnsemblData=${PSEUDOPIPE_HOME}/bin/downloadEnsemblData.sh
export processEnsemblFiles=${PSEUDOPIPE_HOME}/bin/processEnsemblFiles.sh
export ppipe=${PSEUDOPIPE_HOME}/ext/ppipe.sh
export blastHandler=${PSEUDOPIPE_HOME}/core/processBlastOutput.py
export genPgeneResult=${PSEUDOPIPE_HOME}/ext/genPgeneResult.sh
export genFullAln=${PSEUDOPIPE_HOME}/ext/genFullAln.sh 
export genPgeneResultExon=${PSEUDOPIPE_HOME}/ext/genPgeneResultExon.sh
export genPseudoGtf=${PSEUDOPIPE_HOME}/ext/genPseudoGtf.py 
export genPseudoIds=${PSEUDOPIPE_HOME}/ext/genPseudoIds.sh 
export genIdMappings=${PSEUDOPIPE_HOME}/ext/genIdMappings.py 
export ppipeExonIntercect=${PSEUDOPIPE_HOME}/ext/ppipeExonIntercect.py 


