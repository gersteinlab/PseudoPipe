#!/usr/bin/env python3

import os
import re
import sys
from functools import reduce
import operator

from openOrFail import openOrFail  # Assuming this helper is available

# Labels for a row of data
# First set are labels for data from GFF input, second set are added fields.
dataLabels = ['F1', 'F2', 'F3', 'ChromStart', 'ChromEnd', 'Strand',
              'Query', 'MatchId', 'GeneID', 'ExonRank', 'NumOfExons', 'UniqueName',
              'QueryStart', 'QueryEnd', 'QueryLen', 'Expect', 'Ident', 'Polya'] + \
             ['Chr', 'Band', 'Frac', 'NumInserts', 'NumDeletes',  'NumShifts',
              'NumStops', 'Disable', 'QuerySeq', 'MatchSeq']

# Define each label as a manifest constant with its position in the list as its value.
for lIndex in range(len(dataLabels)):
    globals()[dataLabels[lIndex]] = lIndex

(BandName, BandBegin, BandEnd) = (0, 1, 2)
bandHash = {}

def getBand(chr, matchId, chromStart, chromEnd):
    #==============================================
    # Obtain the cytogenic band of the exon/gene
    #============================================== [zz]

    print(f'{chr}\t{chromStart}\t{chromEnd}')

    chrBandHash = bandHash.get(chr, [])
    for x in range(len(chrBandHash)):
        (n, b, e) = chrBandHash[x]
        if chromStart >= b and chromEnd <= (e + 10):
            return n

        if x + 1 < len(chrBandHash):
            if chromStart >= b and chromEnd < chrBandHash[x + 1][BandEnd]:
                overlap = e - chromStart + 1
                if overlap >= 0.5 * (chromEnd - chromStart + 1):
                    return n
                return chrBandHash[x + 1][BandName]

        if chromStart <= e:
            sys.stderr.write(f'Failed to obtain cytogenic info for {matchId}\n')
            sys.exit(1)

    print('potential bug, but returning null band just like zz')
    return None

def calIdentity(s1, s2):
    #===========================================================
    # Return identical number of residues between two sequences
    #=========================================================== [zz]
    if not s1 or not s2:
        sys.stderr.write('string empty\n')
        sys.exit(1)

    if len(s1) != len(s2):
        sys.stderr.write('the strings have different length\n')
        sys.exit(1)

    return sum(s1[i] == s2[i] for i in range(len(s1)))

import re

alignmentMarksRE = re.compile(r'[/\\Xx*]')
alignmentMarksNoStarRE = re.compile(r'[/\\Xx]')
alignmentMarksNoXRE = re.compile(r'[/\\*]')
manyDashesRE = re.compile(r'-{21,}')

def checkDisable(querySeq, matchSeq):
    #===============================================================================================
    # The idea is to check the n-term and c-term ends of the alignment to exclude
    # the suspicious low-confidence residues, and then check whether the high-confidence
    # sequence contains any disablement. The high confidence alignment starts with 4 residues
    # with over 2 identity, and also with 5 out of 10 identical residues. Long stretch of insertions 
    # in the match_seq are also considered as low-confidence alignment
    #=============================================================================================== [zz]

    leng = len(matchSeq)

    if not alignmentMarksRE.search(matchSeq): 
        return '0'

    lengTest = 5
    lengTest2 = 10

    posNterm = None
    for i in range(leng - lengTest2 + 1):
        ident  = calIdentity(querySeq[i:i+lengTest], matchSeq[i:i+lengTest])
        ident2  = calIdentity(querySeq[i:i+lengTest2], matchSeq[i:i+lengTest2])

        if ident >= 2 and ident2 >= 5:
            posNterm = i + 3
            break

    posCterm = None
    for i in range(leng - 1, lengTest2 - 2, -1):
        ident  = calIdentity(querySeq[i-lengTest+1:i+1], matchSeq[i-lengTest+1:i+1])
        ident2  = calIdentity(querySeq[i-lengTest2+1:i+1], matchSeq[i-lengTest2+1:i+1])

        if ident >= 2 and ident2 >= 5:
            posCterm = i - 3
            break

    if posNterm is None or posCterm is None: 
        return 'd'

    querySeq = querySeq[posNterm:posCterm+1]
    matchSeq = matchSeq[posNterm:posCterm+1]

    posArray = [m.span() for m in manyDashesRE.finditer(querySeq)]

    if posArray:
        start = 0
        tmpSeq = ''
        for (gb, ge) in posArray:
            tmpSeq += matchSeq[start:gb]
            start = ge
        tmpSeq += matchSeq[start:]
        matchSeq = tmpSeq

    if alignmentMarksNoXRE.search(matchSeq): 
        return 'D'

    return 'd'

# Main
if len(sys.argv) > 1:
    chrNames = sys.argv[1:]
else:
    chrNames = [str(i) for i in range(1, 20)] + ['X']

print(f'...running {sys.argv[0]} ...')

# This section is commented out to skip karyotype file loading
# bandFile = openOrFail('/path/to/karyotype.txt.sorted.table', 'r')
# for line in bandFile:
#     f = line.split('\t')
#     try:
#         bandHash[f[1]].append((f[4], int(f[2]), int(f[3])))
#     except:
#         bandHash[f[1]] = [(f[4], int(f[2]), int(f[3]))]
# bandFile.close()

gffHash = {}

try:
    os.makedirs('./pexons')
except FileExistsError:
    pass

for chr in chrNames:
    print(f'...working on {chr}...')

    oldGFFFile = openOrFail(f'./polya/{chr}.polya.1000.gff', 'r')
    oldFAFile = openOrFail(f'./step_3/{chr}.fasta.clean.3.fa', 'r')
    newGFFFile = openOrFail(f'./pexons/{chr}.pexon.gff', 'w')
    newFAFile = openOrFail(f'./pexons/{chr}.pexon.fa', 'w')

    next(oldGFFFile)  # skip header line
    sortedKeys = []
    for line in oldGFFFile:
        f = line.strip().split('\t')
        for l in [ChromStart, ChromEnd, QueryStart, QueryEnd, QueryLen]:
            f[l] = int(f[l])
        frac = '%.2f' % ((float(f[QueryEnd] - f[QueryStart] + 1)) / f[QueryLen])
        band = 'NoBandData'
        sortedKeys.append(f[MatchId])
        gffHash[f[MatchId]] = f + [chr, chr + band, frac, -1, -1, -1, -1, '', '', '']

    oldGFFFile.close()
    print('...finish reading karyo band...')

    for line in oldFAFile:
        try:
            matchId = line.split()[0][1:]
        except IndexError:
            sys.stderr.write(f'failed to parse following line in {oldFAFile.name}:\n{line}')
            sys.exit(1)

        gffMatch = gffHash[matchId]

        querySeq = next(oldFAFile).strip()
        gffMatch[QuerySeq] = querySeq

        matchSeq = next(oldFAFile).strip()
        gffMatch[MatchSeq] = matchSeq

        gffMatch[NumInserts] = querySeq.count('-')
        gffMatch[NumDeletes] = matchSeq.count('-')
        gffMatch[NumShifts] = matchSeq.count('\\') + matchSeq.count('/')
        gffMatch[NumStops] = matchSeq.count('X') + matchSeq.count('x') + matchSeq.count('*')

        gffMatch[Disable] = checkDisable(gffMatch[QuerySeq], gffMatch[MatchSeq])
        print(f'{matchId} {gffMatch[Disable]}')

    oldFAFile.close()

    newGFFFile.write('\t'.join(['#chr', 'pexon', 'pexon', 'band', 'chrom_start', 'chrom_end', 'strand',
                                'query', 'match_id', 'gene_id', 'exon_rank', 'num_of_exons', 'unique_name',
                                'query_start', 'query_end', 'query_len', 'frac', 'numInserts', 'numDeletes',
                                'numShifts', 'numStops', 'expect', 'ident', 'polya', 'disable']) + '\n')

    for id in sortedKeys:
        gff = gffHash[id]

        newGFFFile.write('\t'.join([gff[Chr], 'exon', 'exon'] +
                                   [str(gff[l]) for l in [Band, ChromStart, ChromEnd, Strand, Query]] +
                                   [id] +
                                   [str(gff[l]) for l in [GeneID, ExonRank, NumOfExons, UniqueName,
                                                        QueryStart, QueryEnd, QueryLen, Frac,
                                                        NumInserts, NumDeletes, NumShifts, NumStops,
                                                        Expect, Ident, Polya, Disable]]) + '\n')

        newFAFile.write(' '.join(['>' + id, gff[Chr]] +
                                 [str(gff[l]) for l in [Strand, ChromStart, ChromEnd]] +
                                 [id] +
                                 [str(gff[l]) for l in [GeneID, Query, UniqueName,
                                                      QueryStart, QueryEnd, QueryLen, Frac,
                                                      NumInserts, NumDeletes, NumShifts, NumStops,
                                                      Expect, Ident, Polya, Disable]]) + '\n')
        newFAFile.write(gff[QuerySeq] + '\n')
        newFAFile.write(gff[MatchSeq] + '\n')

    newGFFFile.close()
    newFAFile.close()

