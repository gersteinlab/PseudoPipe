#!/usr/bin/env python3

import os
import sys
import pickle
from functools import cmp_to_key
from openOrFail import openOrFail
from pfpo2 import parseTFastyOutput

# Define dataLabels and label indices
dataLabels = ['F1', 'F2', 'F3', 'ChromStart', 'ChromEnd', 'Strand',
              'Query', 'MatchId', 'ExonRank', 'NumOfExons', 'UniqueName',
              'QueryStart', 'QueryEnd', 'QueryLen', 'Expect', 'Score'] + ['Chr', 'Identity', 'MatchSeq', 'QuerySeq']
labelIndex = {label: idx for idx, label in enumerate(dataLabels)}

print(f'...running {sys.argv[0]}...')

chrNames = sys.argv[1:] if len(sys.argv) > 1 else [str(i) for i in range(1, 20)] + ['X']

os.makedirs('./step_3', exist_ok=True)

for chr in chrNames:
    print(f'...working on {chr}...')
    fx2seqId = pickle.load(open(f'fastaOut/{chr}_fx2seqId.p', 'rb'))

    gffHash = {}

    with openOrFail(f'./gff/extended/{chr}.extended.gff', 'r') as oldGFFFile:
        for line in oldGFFFile:
            line = line.strip()
            if line.startswith('#'):
                continue
            f = line.split()
            f[labelIndex['ChromStart']] = int(f[labelIndex['ChromStart']])
            f[labelIndex['ChromEnd']] = int(f[labelIndex['ChromEnd']])
            gffHash[f[labelIndex['UniqueName']]] = f + ['', '', '', '']

    with openOrFail(f'./fastaOut/{chr}.fasta.align.log', 'r') as infile:
        tFasta = parseTFastyOutput(infile)

    for queryKey in tFasta:
        for matchId, (proChroPos, header, summaryData, matches, trailer) in tFasta[queryKey].items():
            match, mVals, qLab, qVals, qSeq, tLab, tVals, tSeq = matches[0]
            tStart, tStop = int(tVals['al_start']), int(tVals['al_stop'])

            # the summary line begins with ~45 quoted characters from the input
            # file's def line (which may include spaces); tfasty then adds four
            # fields: strand, opt, bits, e(1). Count from the end to get strand.
            strand = '-+'['[f]' == summaryData[0][-5]]

            matchId = fx2seqId[matchId]
            gff = gffHash[matchId]
            original_chrom_start = gff[labelIndex['ChromStart']]

            if strand == '+':
                # New Start = Original Start + Relative Start - 1
                gff[labelIndex['ChromStart']] = original_chrom_start + tStart - 1
                # New End = Original Start + Relative End - 1
                gff[labelIndex['ChromEnd']] = original_chrom_start + tStop - 1
            else:
                # New Start = Original Start + Relative End - 1 (reversed)
                gff[labelIndex['ChromStart']] = original_chrom_start + tStop - 1
                # New End = Original Start + Relative Start - 1 (reversed)
                gff[labelIndex['ChromEnd']] = original_chrom_start + tStart - 1

            gff[labelIndex['Chr']] = chr
            gff[labelIndex['Query']] = fx2seqId[queryKey].split('===', 1)[0]
            gff[labelIndex['QueryStart']] = qVals['al_start']
            gff[labelIndex['QueryEnd']] = qVals['al_stop']
            gff[labelIndex['Strand']] = strand
            gff[labelIndex['QueryLen']] = qVals['sq_len']
            gff[labelIndex['QuerySeq']] = qSeq
            gff[labelIndex['MatchSeq']] = tSeq
            gff[labelIndex['Score']] = mVals['sy_score']
            gff[labelIndex['Identity']] = mVals['sy_ident']

    with openOrFail(f'./step_3/{chr}.fasta.raw.gff', 'w') as newGFFFile, \
         openOrFail(f'./step_3/{chr}.fasta.raw.fa', 'w') as newFAFile:

        newGFFFile.write('\t'.join(['#chr', 'extd', 'alned', 'chrom_start', 'chrom_end', 'strand', 'query',
                                    'match_id', 'exonRank', 'num_of_exons', 'unique_name', 'query_start',
                                    'query_end', 'query_len', 'expect', 'score', 'ident']) + '\n')

        def cmp_chrom_end(a, b):
            return gffHash[b][labelIndex['ChromEnd']] - gffHash[a][labelIndex['ChromEnd']]

        def cmp_chrom_start(a, b):
            return gffHash[a][labelIndex['ChromStart']] - gffHash[b][labelIndex['ChromStart']]

        gffKeys = list(gffHash.keys())
        gffKeys = sorted(gffKeys, key=cmp_to_key(cmp_chrom_end))
        gffKeys = sorted(gffKeys, key=cmp_to_key(cmp_chrom_start))

        sortedMatches = []
        if gffKeys:  # empty chromosome: no alignments
            prevGffKey = gffKeys.pop(0)

            for k in gffKeys:
                gff = gffHash[k]
                prevGff = gffHash[prevGffKey]

                if (gff[labelIndex['Strand']] != prevGff[labelIndex['Strand']] or
                    gff[labelIndex['Query']] != prevGff[labelIndex['Query']] or
                    gff[labelIndex['ChromStart']] > prevGff[labelIndex['ChromEnd']]):
                    sortedMatches.append(prevGffKey)
                    prevGffKey = k
                elif (gff[labelIndex['Query']] == prevGff[labelIndex['Query']] and
                      gff[labelIndex['ChromStart']] == prevGff[labelIndex['ChromStart']] and
                      gff[labelIndex['ChromEnd']] > prevGff[labelIndex['ChromEnd']]):
                    print(f'... {k} contains {prevGffKey}, ignored ...')
                elif (gff[labelIndex['Query']] == prevGff[labelIndex['Query']] and
                      gff[labelIndex['ChromStart']] >= prevGff[labelIndex['ChromStart']] and
                      gff[labelIndex['ChromEnd']] <= prevGff[labelIndex['ChromEnd']]):
                    print(f'... {prevGffKey} contains {k}, ignored ...')
                elif (gff[labelIndex['Query']] == prevGff[labelIndex['Query']] and
                      gff[labelIndex['ChromStart']] <= prevGff[labelIndex['ChromEnd']]):
                    print(f'...{k} overlaps with {prevGffKey}, do nothing...')
                    sortedMatches.append(prevGffKey)
                    prevGffKey = k
                else:
                    raise AssertionError('logic problem in remove redundant matches')

            sortedMatches.append(prevGffKey)

        for k in sortedMatches:
            gff = gffHash[k]
            gff[labelIndex['ChromStart']] = str(gff[labelIndex['ChromStart']])
            gff[labelIndex['ChromEnd']] = str(gff[labelIndex['ChromEnd']])

            newGFFFile.write('\t'.join([
                gff[labelIndex['Chr']], 'extd', 'alned'] +
                [gff[labelIndex[f]] for f in ['ChromStart', 'ChromEnd', 'Strand', 'Query', 'MatchId', 'ExonRank', 'NumOfExons']] +
                [k] +
                [gff[labelIndex[f]] for f in ['QueryStart', 'QueryEnd', 'QueryLen', 'Expect', 'Score', 'Identity']]
            ) + '\n')

            newFAFile.write(' '.join(['>' + k, gff[labelIndex['Chr']]] +
                                     [gff[labelIndex[l]] for l in ['Strand', 'ChromStart', 'ChromEnd', 'Query', 'MatchId', 'QueryStart', 'QueryEnd', 'QueryLen', 'Expect', 'Score']]) + '\n')

            newFAFile.write('%s\n%s\n' % (
                ''.join([s[:-1] for s in gff[labelIndex['QuerySeq']]]),
                ''.join([s[:-1] for s in gff[labelIndex['MatchSeq']]])
            ))

