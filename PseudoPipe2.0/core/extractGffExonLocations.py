#!/usr/bin/env python3
#
# extractGffExonLocations.py
#
# GFF/GTF replacement for extractKPExonLocations-April2025.py.
#
# The legacy script derived per-chromosome exon location files
# (chr<name>_exLocs) from six Ensembl MySQL dump tables. This script
# derives the same files from a single genome annotation in GTF or
# GFF3 format (plain or gzipped), e.g.:
#
#   https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz
#   https://ftp.ensembl.org/pub/release-115/gff3/homo_sapiens/Homo_sapiens.GRCh38.115.gff3.gz
#
# Only exons that belong to transcripts represented in the peptide
# FASTA (the "known peptide" set, matching the legacy behaviour) are
# written. Transcripts are matched by, in order:
#   1. the "transcript:<ID>" token in Ensembl pep FASTA headers,
#   2. the protein IDs themselves (first word of each header), via the
#      protein_id attributes on CDS features, and
#   3. the pep header ID itself, matched directly against the
#      annotation's transcript_id -- some non-Ensembl pipelines (e.g.
#      CAT/Liftoff, which names query proteins after their own
#      transcript, like "CHM13_T0026501") use the transcript id as the
#      pep FASTA header rather than a distinct protein id.
# If none of these yields a match (still non-Ensembl-style inputs), the
# script falls back to all protein-coding transcripts and says so.
#
# Masking is TRANSCRIPT-level by default, exactly matching the legacy
# mysql-table-based script (which kept only exon_transcript.txt rows
# whose transcript belongs to a known peptide). With --gene-level, once
# a gene has >=1 matched transcript, exons from ALL of that gene's
# transcript isoforms are included instead -- a deliberately more
# conservative option: a hit that overlaps *any* isoform of a real
# gene is treated as "real gene", not just one that overlaps the exact
# isoform that was queried. Note this diverges from legacy output.
#
# Output format (per chromosome, sorted by start then end):
#   <n> <chrom> <start> <end> <strand>     (tab-separated)
# Start/end are in columns 2 and 3 (0-based), so the pipeline's
# ExonMaskFields='2 3' contract is unchanged. Files are named
# chr<chrom>_exLocs, where <chrom> is the annotation's own sequence
# name -- this matches the chr%s_exLocs template as long as the
# annotation and the DNA FASTA use the same chromosome naming.
#
# Usage:
#   extractGffExonLocations.py [--gene-level] <pep FASTA> <annotation .gtf|.gff3[.gz]> [output dir]
#
# Date: 2026-08

import gzip
import os
import re
import sys


def openMaybeGzip(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path, 'r')


def stripVersion(sid):
    # ENST00000456328.2 -> ENST00000456328
    return re.sub(r'\.\d+$', '', sid)


def parseGtfAttributes(s):
    attrs = {}
    for m in re.finditer(r'(\w+)\s+"([^"]*)"', s):
        attrs[m.group(1)] = m.group(2)
    return attrs


def parseGff3Attributes(s):
    attrs = {}
    for part in s.strip().split(';'):
        if '=' in part:
            k, v = part.split('=', 1)
            attrs[k.strip()] = v.strip()
    return attrs


def detectFormat(path):
    """Return 'gtf' or 'gff3' by extension, falling back to content sniffing."""
    base = path[:-3] if path.endswith('.gz') else path
    ext = os.path.splitext(base)[1].lower()
    if ext == '.gtf':
        return 'gtf'
    if ext in ('.gff', '.gff3'):
        return 'gff3'
    with openMaybeGzip(path) as f:
        for line in f:
            if line.startswith('##gff-version'):
                return 'gff3'
            if line.startswith('#'):
                continue
            attrs = line.rstrip('\n').split('\t')[-1]
            return 'gtf' if re.search(r'\w+\s+"', attrs) else 'gff3'
    sys.exit('Error: could not determine annotation format of %s' % path)


def readPepIds(pepFile):
    """Collect protein IDs and (if present) transcript IDs from pep FASTA headers."""
    pepIds, trIds = set(), set()
    with openMaybeGzip(pepFile) as f:
        for line in f:
            if not line.startswith('>'):
                continue
            fields = line[1:].split()
            pepIds.add(stripVersion(fields[0]))
            for field in fields[1:]:
                if field.startswith('transcript:'):
                    trIds.add(stripVersion(field[len('transcript:'):]))
    return pepIds, trIds


def gffParentTranscript(attrs):
    # Ensembl GFF3 uses Parent=transcript:ENST...; others use the bare ID.
    parent = attrs.get('Parent', '')
    parent = parent.split(',')[0]
    if parent.startswith('transcript:'):
        parent = parent[len('transcript:'):]
    return stripVersion(parent)


def gffParentGene(attrs):
    # Ensembl GFF3 "transcript"/"mRNA" rows use Parent=gene:ENSG...;
    # CAT/Liftoff-style rows carry gene_id= directly.
    gid = attrs.get('gene_id', '')
    if gid:
        return stripVersion(gid)
    parent = attrs.get('Parent', '').split(',')[0]
    if parent.startswith('gene:'):
        parent = parent[len('gene:'):]
    return stripVersion(parent)


def scanAnnotation(annFile, fmt):
    """One pass over the annotation.

    Returns:
      exonsByTr: transcript id -> list of (chrom, start, end, strand)
      tr2pep:    transcript id -> protein id (from CDS features)
      codingTr:  set of transcript ids flagged protein_coding
      tr2gene:   transcript id -> gene id
    """
    exonsByTr, tr2pep, codingTr, tr2gene = {}, {}, set(), {}
    with openMaybeGzip(annFile) as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9:
                continue
            ftype = fields[2]
            if ftype not in ('exon', 'CDS', 'transcript', 'mRNA'):
                continue
            if fmt == 'gtf':
                attrs = parseGtfAttributes(fields[8])
                tr = stripVersion(attrs.get('transcript_id', ''))
            else:
                attrs = parseGff3Attributes(fields[8])
                tr = (gffParentTranscript(attrs) if ftype in ('exon', 'CDS')
                      else stripVersion(attrs.get('transcript_id') or attrs.get('ID', '')))
            if not tr:
                continue
            if ftype in ('transcript', 'mRNA'):
                # Gene-id-only rows: record the mapping and move on, no
                # coordinates to collect here.
                gid = gffParentGene(attrs) if fmt == 'gff3' else stripVersion(attrs.get('gene_id', ''))
                if gid:
                    tr2gene[tr] = gid
                continue
            if tr not in tr2gene:
                gid = gffParentGene(attrs) if fmt == 'gff3' else stripVersion(attrs.get('gene_id', ''))
                if gid:
                    tr2gene[tr] = gid
            if ftype == 'exon':
                exonsByTr.setdefault(tr, []).append(
                    (fields[0], int(fields[3]), int(fields[4]), fields[6],
                     stripVersion(attrs.get('exon_id', ''))))
                biotype = (attrs.get('transcript_biotype')
                           or attrs.get('gene_biotype')
                           or attrs.get('biotype') or '')
                if biotype == 'protein_coding':
                    codingTr.add(tr)
            else:  # CDS
                pep = attrs.get('protein_id', '')
                if not pep and fmt == 'gff3':
                    cid = attrs.get('ID', '')
                    if cid.startswith('CDS:'):
                        pep = cid[len('CDS:'):]
                if pep:
                    tr2pep[tr] = stripVersion(pep)
                else:
                    # A transcript with a CDS is coding even without a protein_id.
                    codingTr.add(tr)
    return exonsByTr, tr2pep, codingTr, tr2gene


def main():
    args = sys.argv[1:]
    geneLevel = '--gene-level' in args
    if geneLevel:
        args.remove('--gene-level')
    if len(args) not in (2, 3):
        sys.exit('Usage: %s [--gene-level] <pep FASTA> <annotation .gtf|.gff3[.gz]> [output dir]'
                 % sys.argv[0])
    pepFile, annFile = args[0], args[1]
    outDir = args[2] if len(args) == 3 else '.'
    os.makedirs(outDir, exist_ok=True)

    fmt = detectFormat(annFile)
    print('Annotation format: %s' % fmt)

    pepIds, pepTrIds = readPepIds(pepFile)
    print('Peptides in %s: %d (with transcript tags: %d)'
          % (pepFile, len(pepIds), len(pepTrIds)))

    exonsByTr, tr2pep, codingTr, tr2gene = scanAnnotation(annFile, fmt)

    # Transcripts backing a peptide in the pep file
    keep = set(tr for tr in exonsByTr if tr in pepTrIds)
    keep.update(tr for tr, pep in tr2pep.items() if pep in pepIds)
    # Non-Ensembl inputs (e.g. CAT/Liftoff) commonly use the transcript id
    # itself as the pep FASTA header -- match those directly too.
    keep.update(tr for tr in exonsByTr if tr in pepIds)

    if not keep:
        print('Warning: no transcript in the annotation matches the peptide '
              'FASTA; falling back to all protein-coding transcripts.')
        keep = codingTr | set(tr2pep)
    if not keep:
        sys.exit('Error: no coding transcripts found in %s' % annFile)
    print('Transcripts directly matched to the query set: %d' % len(keep))

    if geneLevel:
        # Expand to gene level: once a gene has >=1 matched transcript, pull
        # in exons from all of that gene's transcript isoforms (see header).
        matchedGenes = set(tr2gene[tr] for tr in keep if tr in tr2gene)
        keep |= set(tr for tr, g in tr2gene.items() if g in matchedGenes)
        print('Genes with >=1 matched transcript: %d' % len(matchedGenes))
        print('Transcripts contributing exon masks (gene-level): %d' % len(keep))

    # One row per exon, like the legacy exon.txt table: an Ensembl exon shared
    # by several transcripts is written once (keyed by its exon_id), but
    # distinct exons that happen to share coordinates each keep their own row,
    # because the legacy locateMatch filter's decisions depend on them (it
    # reasons about exon *indices*). Without an exon_id (e.g. CAT/Liftoff),
    # fall back to one row per distinct coordinate.
    byChrom = {}
    for tr in keep:
        for chrom, start, end, strand, eid in exonsByTr.get(tr, []):
            key = eid if eid else (start, end, strand)
            byChrom.setdefault(chrom, {})[key] = (start, end, strand)

    for chrom, locs in byChrom.items():
        # Don't double up "chr" if the annotation's own sequence names
        # already carry it (e.g. CHM13/T2T-style "chr1", vs. Ensembl-style
        # bare "1") -- otherwise this silently writes chrchr1_exLocs, which
        # ExonMaskTemplate (chr%s_exLocs) will never find.
        prefix = '' if chrom.startswith('chr') else 'chr'
        outPath = os.path.join(outDir, '%s%s_exLocs' % (prefix, chrom))
        with open(outPath, 'w') as out:
            for n, (start, end, strand) in enumerate(sorted(locs.values()), 1):
                st = '1' if strand == '+' else '-1' if strand == '-' else '0'
                out.write('%d\t%s\t%d\t%d\t%s\n' % (n, chrom, start, end, st))
    print('Wrote %d chr*_exLocs files to %s'
          % (len(byChrom), os.path.abspath(outDir)))


if __name__ == '__main__':
    main()
