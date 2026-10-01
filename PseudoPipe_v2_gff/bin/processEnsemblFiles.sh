#!/bin/bash
#
# processEnsemblFiles.sh
#
# Description
# -----------
# Preprocesses genome, peptide, and GFF/GTF annotation files for
# downstream sequence alignment and exon-based analyses.
#
# This script:
#   - Decompresses repeat-masked and chromosome-level DNA FASTA files
#   - Concatenates repeat-masked DNA into a single FASTA
#   - Builds a BLAST nucleotide database from repeat-masked DNA
#   - Decompresses peptide FASTA files
#   - Extracts per-chromosome exon locations from the GFF/GTF annotation
#   - Generates a job configuration file for downstream pipeline steps
#
# This is the GTF/GFF3-input variant of processEnsemblFiles.sh: it
# replaces the six Ensembl MySQL dump tables the mysql/-based version
# requires with a single GTF or GFF3 annotation file (plain or
# gzipped), read by extractGffExonLocations.py. Any organism/assembly
# with a GTF or GFF3 annotation works, not just Ensembl releases with
# published MySQL dumps -- e.g. CHM13/T2T-style CAT/Liftoff annotations.
#
# Inputs
# ------
# Argument 1:
#   target_dir
#     Directory containing subdirectories:
#       - dna/
#       - pep/
#       - gff/
#
# Required files (relative to target_dir):
#   dna/*.dna_rm*.fa.gz
#   dna/*.dna.chr*.fa.gz
#   pep/*.pep.all.fa.gz
#   gff/*.gtf[.gz] or gff/*.gff3[.gz] or gff/*.gff[.gz]
#     (exactly one annotation file; chromosome names must match the DNA FASTA)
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
#   gff/
#     - chr*_exLocs              (exon location files)
#
#   <target_dir>/`basename target_dir`.conf
#     Job configuration file defining paths for downstream analysis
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

cd gff
annFile=""
for f in *.gtf *.gtf.gz *.gff3 *.gff3.gz *.gff *.gff.gz; do
    if [ -f "$f" ]; then
        annFile="$f"
        break
    fi
done
if [ -z "$annFile" ]; then
    echo "Error: no .gtf/.gff3/.gff annotation file found in gff/"
    exit 1
fi
echo Extracting Exons from $annFile
# EXTRACT_EXLOC_OPTS passes options to the extractor, e.g.
#   EXTRACT_EXLOC_OPTS=--gene-level   (CAT/Liftoff-style annotations such as CHM13/T2T)
$extractExLoc $EXTRACT_EXLOC_OPTS ../pep/*.pep.all.fa "$annFile" .
# Mask files are named chr<seq>_exLocs, and the pipeline looks them up as
# <template> % <sequence name>. Sequence names that already start with "chr"
# (e.g. CHM13/T2T) therefore need the template %s_exLocs instead of chr%s_exLocs.
firstSeq=$(zcat -f "$annFile" | grep -v '^#' | head -n 1 | cut -f1)
case "$firstSeq" in
    chr*) exonTemplate='%s_exLocs' ;;
    *)    exonTemplate='chr%s_exLocs' ;;
esac
cd ..

echo Generating Job Configuration File
targetDir=`pwd`
jobConf=$targetDir/`basename $targetDir`.conf
cfilePrefix=`cd dna; ls *.dna_rm.chromosome.* | head -n 1 | sed 's/\(.*\)\.dna_rm\.chromosome\..*/\1/'`
echo masked:$targetDir/dna/dna_rm.fa > $jobConf
echo dna:$targetDir/dna/$cfilePrefix.dna.chromosome.%s.fa >> $jobConf
echo exons:$targetDir/gff/$exonTemplate >> $jobConf
echo pep:$targetDir/pep/$cfilePrefix.pep.all.fa >> $jobConf
