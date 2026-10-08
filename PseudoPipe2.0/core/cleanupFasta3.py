#!/usr/bin/env python3

import re
import sys
from openOrFail import openOrFail

# Labels for a row of data
dataLabels = ['F1', 'F2', 'F3', 'ChromStart', 'ChromEnd', 'Strand',
              'Query', 'GeneName', 'UniqueName', 'QueryStart', 'QueryEnd', 'QueryLen',
              'Expect', 'Score', 'Ident', 'Chr', 'ExonRank', 'NumOfExons']

# Define each label as a manifest constant with its position in the list as its value
for lIndex in range(len(dataLabels)):
    globals()[dataLabels[lIndex]] = lIndex

# Main script execution
print(f'...running {sys.argv[0]}...')

# Determine chromosomes to process
if len(sys.argv) > 1:
    chrNames = sys.argv[1:]
else:
    chrNames = [str(i) for i in range(1, 20)] + ['X']

nameTagRE = re.compile(r'^>(\S+)\s+')

for chr in chrNames:
    print(f'...working on {chr}...')

    oldGffFile = openOrFail(f'./step_3/{chr}.fasta.clean.2.gff', 'r')
    oldGffFile.readline()  
    oldFaFile = openOrFail(f'./step_3/{chr}.fasta.clean.2.fa', 'r')
    newGffFile = openOrFail(f'./step_3/{chr}.fasta.clean.3.gff', 'w')
    newFaFile = openOrFail(f'./step_3/{chr}.fasta.clean.3.fa', 'w')

    newGffFile.write('\t'.join([
        '#chr', 'clean3', 'clean3', 'chrom_start', 'chrom_end', 'strand',
        'query', 'match_id', 'gene_id', 'exon_rank', 'num_of_exons', 'unique_name',
        'query_start', 'query_end', 'query_len', 'expect', 'ident']) + '\n')

    # Data structures for processing
    lastChromStart = 0
    geneStructure = {}
    gffHash = {}
    sortedNames = []

    # Read through the GFF file to get the number of exons for each gene
    for line in oldGffFile:
        if line.startswith('#'):
            continue
        f = line.strip().split('\t') + [chr, 0, 0]  # initial values for chr, exon rank, and number
        chromStart = int(f[ChromStart])

        if chromStart < lastChromStart:
            sys.stderr.write(f'{chromStart} < {lastChromStart}\nfailed in parsing {line}')
            sys.exit(1)

        lastChromStart = chromStart

        # Determine exon_rank
        if f[GeneName] in geneStructure:
            geneStructure[f[GeneName]] += 1
        else:
            geneStructure[f[GeneName]] = 1
        f[ExonRank] = geneStructure[f[GeneName]]

        gffHash[f[UniqueName]] = f
        sortedNames.append(f[UniqueName])

    oldGffFile.close()

    # Read in query and match sequences
    faHash = {}
    for line in oldFaFile:
        mo = nameTagRE.match(line)
        if not mo:
            sys.stderr.write(f'Failed to parse following line:\n{line}')
            sys.exit(1)

        name = mo.groups()[0]
        faHash[name] = (oldFaFile.readline(), oldFaFile.readline())

    oldFaFile.close()

    # Write out the new GFF and FA
    for match in sortedNames:
        geneName = gffHash[match][GeneName]
        gff = gffHash[match]
        numOfExons = geneStructure[geneName]
        gff[NumOfExons] = numOfExons

        matchId = geneName
        if numOfExons > 1:
            matchId += f'.{gff[ExonRank]}'

        newGffFile.write('\t'.join([gff[Chr], 'clean3', 'clean3',
                                    gff[ChromStart], gff[ChromEnd], gff[Strand], gff[Query],
                                    f'{chr}==={matchId}', f'{chr}==={geneName}',
                                    str(gff[ExonRank]), str(gff[NumOfExons]), match,
                                    gff[QueryStart], gff[QueryEnd], gff[QueryLen],
                                    gff[Expect], gff[Ident]]) + '\n')

        newFaFile.write(f'  '.join([f'>{chr}==={matchId}',
                                    gff[ChromStart], gff[ChromEnd], gff[Strand], gff[Query],
                                    str(gff[ExonRank]), str(gff[NumOfExons]), f'{chr}==={match}',
                                    gff[QueryStart], gff[QueryEnd], gff[QueryLen],
                                    gff[Expect], gff[Ident]]) + '\n')
        newFaFile.write(''.join(faHash[match]))

    newGffFile.close()
    newFaFile.close()

