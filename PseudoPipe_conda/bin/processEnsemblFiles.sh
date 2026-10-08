#!/bin/bash
#
# processEnsemblFiles.sh
#
# Description
# -----------
# Preprocesses Ensembl genome, peptide, and MySQL annotation files
# for downstream sequence alignment and exon-based analyses.
#
# This script:
#   - Decompresses repeat-masked and chromosome-level DNA FASTA files
#   - Concatenates repeat-masked DNA into a single FASTA
#   - Builds a BLAST nucleotide database from repeat-masked DNA
#   - Decompresses peptide FASTA files
#   - Decompresses Ensembl MySQL annotation tables
#   - Extracts exon locations from peptide sequences
#   - Generates a job configuration file for downstream pipeline steps
#
# Inputs
# ------
# Argument 1:
#   target_dir
#     Directory containing Ensembl subdirectories:
#       - dna/
#       - pep/
#       - mysql/
#
# Required files (relative to target_dir):
#   dna/*.dna_rm*.fa.gz
#   dna/*.dna.chr*.fa.gz
#   pep/*.pep.all.fa.gz
#   mysql/*.gz
#
# Outputs
# -------
# Generated files include:
#
#   dna/
#     - dna_rm.fa                (concatenated repeat-masked genome)
#     - dna_rm.*                 (BLAST database files)
#
#   pep/
#     - *.pep.all.fa             (uncompressed peptide FASTA)
#
#   mysql/
#     - *.txt                    (uncompressed annotation tables)
#     - translation_stable_id.txt
#     - chr*_exLocs               (exon location files)
#
#   <target_dir>/input.conf
#     Job configuration file defining paths for downstream analysis.
#     Consumed by env.sh so ChromosomeFastaTemplate/ProteinQueryFile/etc.
#     never need to be hardcoded per-organism.
#
# Environment
# -----------
# Requires env.sh (sourced at runtime) to define:
#   - extractExLoc   : executable for extracting exon locations
#   - PATH entries for BLAST+ tools (makeblastdb)
#
# Requirements
# ------------
# - POSIX-compliant shell
# - gunzip
# - makeblastdb (BLAST+ v2.10 or higher)
# - coreutils (cut, sed, ls, mktemp)
#
# Usage
# -----
#   cd <target_dir>
#   /path/to/PseudoPipe/bin/processEnsemblFiles.sh .
#
# Example
# -------
#   cd /data/ppipe_input/human
#   ~/PseudoPipe/bin/processEnsemblFiles.sh ./
#
# Notes
# -----
# - Existing files are not re-decompressed.
# - The script is idempotent where possible.
# - Repeat-masked DNA is required for BLAST database construction.
#
# Date
# ----
# 2026-01
#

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

require_extractor() {
    # env.sh returns early unless it is sourced with [input_dir] [output_dir],
    # which would leave the extractor variable empty and make the command below
    # try to execute the peptide FASTA. Fail with something readable instead.
    if [ -z "$1" ]; then
        echo "Error: \$$2 is not set. Source env.sh with its input and output" >&2
        echo "       directories before running this script:" >&2
        echo "         . \$PSEUDOPIPE_HOME/bin/env.sh <input dir> <output dir>" >&2
        exit 1
    fi
}

# ---------------------------------------------------------------------------
# Exon masks
#
# The annotation may be supplied either way, and the input directory decides
# which is used:
#
#   gff/    one GTF or GFF3 file (plain or gzipped). Works for any
#           organism/assembly with such an annotation, including
#           CAT/Liftoff-style ones such as CHM13/T2T.
#   mysql/  the six Ensembl MySQL dump tables, as earlier releases shipped.
#
# Both routes write chr<seq>_exLocs mask files and record the matching
# template in the job configuration below.
# ---------------------------------------------------------------------------
annFile=""
if [ -d gff ]; then
    for f in gff/*.gtf gff/*.gtf.gz gff/*.gff3 gff/*.gff3.gz gff/*.gff gff/*.gff.gz; do
        if [ -f "$f" ]; then
            annFile="$f"
            break
        fi
    done
fi

haveMysql=0
if [ -d mysql ]; then
    for f in mysql/*.gz mysql/*.txt; do
        if [ -f "$f" ]; then
            haveMysql=1
            break
        fi
    done
fi

if [ -n "$annFile" ] && [ $haveMysql -eq 1 ]; then
    echo "Error: both gff/ and mysql/ hold an annotation; keep only one so the" >&2
    echo "       source of the exon masks is unambiguous." >&2
    exit 1
fi

if [ -n "$annFile" ]; then
    require_extractor "$extractGffExLoc" extractGffExLoc
    echo Extracting Exons from $annFile
    # EXTRACT_EXLOC_OPTS passes options to the extractor, e.g.
    #   EXTRACT_EXLOC_OPTS=--gene-level   (CAT/Liftoff annotations such as CHM13/T2T)
    $extractGffExLoc $EXTRACT_EXLOC_OPTS pep/*.pep.all.fa "$annFile" gff
    # Masks are named chr<seq>_exLocs and looked up as <template> % <sequence
    # name>, so names that already start with "chr" need %s_exLocs instead.
    firstSeq=$(zcat -f "$annFile" | grep -v '^#' | head -n 1 | cut -f1)
    case "$firstSeq" in
        chr*) exonSubdir=gff; exonTemplate='%s_exLocs' ;;
        *)    exonSubdir=gff; exonTemplate='chr%s_exLocs' ;;
    esac
elif [ $haveMysql -eq 1 ]; then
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
    require_extractor "$extractExLoc" extractExLoc
    echo Extracting Exons
    $extractExLoc ../pep/*.pep.all.fa
    cd ..
    exonSubdir=mysql
    exonTemplate='chr%s_exLocs'
else
    echo "Error: no annotation found. Provide either gff/ with one .gtf/.gff3/.gff" >&2
    echo "       file, or mysql/ with the Ensembl dump tables." >&2
    exit 1
fi

echo Generating Job Configuration File
targetDir=`pwd`
jobConf=$targetDir/input.conf
cfilePrefix=`cd dna; ls *.dna_rm.chromosome.* | head -n 1 | sed 's/\(.*\)\.dna_rm\.chromosome\..*/\1/'`
echo masked:$targetDir/dna/dna_rm.fa > $jobConf
echo dna:$targetDir/dna/$cfilePrefix.dna.chromosome.%s.fa >> $jobConf
echo exons:$targetDir/$exonSubdir/$exonTemplate >> $jobConf
echo pep:$targetDir/pep/$cfilePrefix.pep.all.fa >> $jobConf
