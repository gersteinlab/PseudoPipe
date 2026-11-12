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
export PATH="${PSEUDOPIPE_HOME}/bin:${PSEUDOPIPE_HOME}/core:${PSEUDOPIPE_HOME}/ext:$PATH"
# If a dependencies/ tree has been installed alongside the pipeline, prefer it;
# otherwise the tools come from PATH (system install, module, or conda).
if [ -d "${PSEUDOPIPE_HOME}/dependencies/ncbi-blast-2.16.0+/bin" ]; then
    export PATH="${PSEUDOPIPE_HOME}/dependencies/ncbi-blast-2.16.0+/bin:$PATH"
fi

# Pseudopipe configuration
export pseudopipe=${PSEUDOPIPE_HOME}/core/runScripts.py
export fastaSplitter=${PSEUDOPIPE_HOME}/ext/splitFasta.py
export sqDedicated=${PSEUDOPIPE_HOME}/ext/sqDedicated.py
export sqDummy=${PSEUDOPIPE_HOME}/ext/sqDummy.py
export extractExLoc=${PSEUDOPIPE_HOME}/core/extractKPExonLocations-April2025.py
# Annotation may be a GTF/GFF3 file or the Ensembl MySQL dump tables;
# processEnsemblFiles.sh picks the extractor from what the input dir holds.
export extractGffExLoc=${PSEUDOPIPE_HOME}/core/extractGffExonLocations.py

# Python configuration
export pythonExec=$(which python3)

# Alignment tools. Resolve to a bundled dependencies/ tree if one is installed,
# otherwise to whatever the environment supplies. Falling back to the bare name
# means a missing tool fails with a readable "command not found" rather than
# silently running nothing.
_pp_resolve() {   # _pp_resolve <bundled path> <command name>
    if [ -x "$1" ]; then printf '%s\n' "$1"
    elif command -v "$2" >/dev/null 2>&1; then command -v "$2"
    else printf '%s\n' "$2"
    fi
}
export makeblastdb=$(_pp_resolve "${PSEUDOPIPE_HOME}/dependencies/ncbi-blast-2.16.0+/bin/makeblastdb" makeblastdb)
export blastExec=$(_pp_resolve "${PSEUDOPIPE_HOME}/dependencies/ncbi-blast-2.16.0+/bin/tblastn" tblastn)
export fastaExec=$(_pp_resolve "${PSEUDOPIPE_HOME}/dependencies/fasta-35.1.5/tfasty35" tfasty35)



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
export FastaProgram=$fastaExec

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


