#!/bin/sh

if [ $# -lt 5 ]; then
    echo "Usage: ppipe [output dir] [masked dna dir] [input dna dir] [input pep dir] [exon mask dir] [PBS?]"
    exit 1
fi

# Re-source env.sh with the input/output directories already exported by the
# caller. A sourced script inherits the CALLER's positional parameters, so a
# bare `. env.sh` would hand it ppipe.sh's own $1..$6 -- env.sh would then set
# inputDir to the output directory and outputDir to the dna_rm.fa path.
. `dirname $0`/../bin/env.sh "$inputDir" "$outputDir"

# Set directory variables
outDir=`if [ ! -d $1 ]; then mkdir -p $1; fi; cd $1; pwd`
rmkDir=`if [ -d $2 ]; then cd $2; pwd; else echo $2; fi`
pepDir=`if [ -d $4 ]; then cd $4; pwd; else echo $4; fi`

# Arguments 3 (input dna dir) and 5 (exon mask dir) are accepted for backward
# compatibility with the legacy invocation but are not used here: this script
# only creates the output tree and writes the BLAST job list. The per-chromosome
# DNA and exon-mask templates are read from $ChromosomeFastaTemplate and
# $ExonMaskTemplate, which env.sh derives from <input dir>/input.conf.

inputDNA=$outDir/dna/dna_all.fa
inputPEP=$outDir/pep/pep_all.fa

echo "Making directories..."
cd $outDir
mkdir -p dna pep blast/stamps blast/output blast/status blast/processed pgenes/minus/log pgenes/minus/stamp pgenes/plus/log pgenes/plus/stamp

echo "Copying sequences..."
if [ ! -f $inputDNA ]; then
    if [ -f $rmkDir ]; then
        echo "rmkDir is a file"
        inputDNA=$rmkDir
    else
        cat $rmkDir/*.fa > $inputDNA
    fi
fi

if [ ! -f $inputPEP ]; then
    if [ -f $pepDir ]; then
        inputPEP=$pepDir
    else
        cat $pepDir/*.fa > $inputPEP
    fi
fi

echo "Formatting the DNA database..."
cd dna
if [ ! -f makeblastdb.log ]; then
    if [ -f $rmkDir -a -f $rmkDir.nin ]; then
        echo "Formatted fa exists"
        for i in $rmkDir.*; do
            ext=`echo $i | sed 's/.*\.\(.*\)/\1/'`
            [ ! -e $inputDNA.$ext ] && ln -s $i $inputDNA.$ext
        done
        touch makeblastdb.log
    else
        echo "Formatting with makeblastdb"
        $makeblastdb -in $inputDNA -dbtype nucl -out $inputDNA
        touch makeblastdb.log
    fi
fi
cd ..

echo "Preparing the BLAST jobs..."
cd blast

if [ ! -f jobs ]; then
    pepNum=`grep '>' $inputPEP | wc -l`
    $pythonExec $fastaSplitter $inputPEP $((($pepNum+359)/360)) 'split%04d'
    for f in split*; do
        echo "cd $(pwd); touch stamps/${f}.Start ; ( $blastExec -task tblastn -outfmt '6 std' -db \"$inputDNA\" -query \"$f\" -out output/${f}.Out -evalue 0.1 -dbsize ${BLAST_DBSIZE:-3100000000}; touch stamps/${f}.Stamp ) > status/${f}.Status 2>&1"
    done > jobs
fi
