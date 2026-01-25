#!/bin/sh
if [ $# -lt 1 ]
then
        echo $0 [target dir]
        exit 0
fi

if [ ! -d $1 ]
then
        echo Target dir \'$1\' not exists
        exit 1
fi

cd $1

. `dirname $0`/env.sh

cd dna
if [ -f "dna_rm.fa" ]; then
    echo "dna_rm.fa already exists. Skipping decompression."
else
    echo "Uncompressing DNAs"
    temp_file=$(mktemp)  # Create a temporary file
    success=0  # Track if any file was successfully uncompressed

    for f in *dna_rm*.fa.gz; do 
        if [ -f "$f" ]; then
            if gunzip -c "$f" >> "$temp_file"; then
                success=1  # At least one file was extracted
            else
                echo "Warning: Failed to extract $f"
            fi
        fi
    done

    if [ $success -eq 1 ]; then
        mv "$temp_file" dna_rm.fa  # Rename temp file only if extraction succeeded
    else
        rm -f "$temp_file"  # Cleanup
        echo "Error: No valid DNA sequences extracted!"
        exit 1
    fi
fi
for f in *dna.chr*.fa.gz; do
         if [ ! -f "${f%.gz}" ]; then
                gunzip $f;
         fi
done
echo Formatting Repeat Masked DNAs
makeblastdb -in dna_rm.fa -dbtype nucl -out dna_rm \
    -parse_seqids -blastdb_version 5 

cd ..

cd pep
echo Uncompressing Peptides
for f in *.pep.all.fa.gz; do
    if [ ! -f "${f%.gz}" ]; then
        gunzip *.pep.all.fa.gz
    fi
done
cd ..

cd mysql
echo Uncompressing Exons
for f in *.gz; do
    if [ ! -f "${f%.gz}" ]; then
        gunzip *.gz
    fi
done
if [ -f "translation.txt" ]; then
    cut translation.txt -f1,7-10 > translation_stable_id.txt
fi
echo Extracting Exons
$extractExLoc ../pep/*.pep.all.fa
cd ..

echo Generating Job Configuration File
targetDir=`pwd`
jobConf=$targetDir/`basename $targetDir`.conf
cfilePrefix=`cd dna; ls *.dna_rm.chromosome.* | head -n 1 | sed 's/\(.*\)\.dna_rm\.chromosome\..*/\1/'`
echo masked:$targetDir/dna/dna_rm.fa > $jobConf
echo dna:$targetDir/dna/$cfilePrefix.dna.chromosome.%s.fa >> $jobConf
echo exons:$targetDir/mysql/chr%s_exLocs >> $jobConf
echo pep:$targetDir/pep/$cfilePrefix.pep.all.fa >> $jobConf
