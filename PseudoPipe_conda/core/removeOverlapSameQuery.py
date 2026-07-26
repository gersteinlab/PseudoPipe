#!/usr/bin/env python3
#===============================================================================
#  Infile:
#        ./gff/ensembl-gene-masked/chr1.ens.gene.masked
#
#  Outfile:
#        ./gff/remove-overlap-same-query/
# Inputs are sorted by chrom_start, masked 
# out overlapping with Ensembl gene annotations. This script removes overlaps
# between matches unless the overlapping matches belong to different queries.
#================================================================================== [zz]

import os
import sys
from openOrFail import openOrFail

# labels for a row of data
(
    Query, ChrId, Ident, Overlap, Positives, Gaps, Strand, QueryStart,
    QueryEnd, QueryLen, MatchStart, MatchEnd, EVal, Score, Original
) = range(15)

def fSignum(f):
    return (f > 0) - (f < 0)

def removeOnlySameQuery(cluster, outFile):
    # Sort by descending Score and ascending EVal (stable sort)
    #cluster.sort(key=lambda x: -x[Score])
    #cluster.sort(key=lambda x: x[EVal])
    cluster.sort(key=lambda x: (x[EVal], -x[Score]))

    picked = []
    for c in cluster:
        cStart, cEnd = c[MatchStart], c[MatchEnd]

        for p in picked:
            pStart, pEnd = p[MatchStart], p[MatchEnd]

            # Determine if overlap is significant
            ol  = cEnd <= pEnd and cStart >= pStart
            ol |= cEnd >= pEnd and cStart <= pStart
            ol |= cEnd <= pEnd and cEnd >= (pStart + 30 - 1)
            ol |= cEnd >= pEnd and cStart <= (pEnd - 30 - 1)

            if not ol:
                continue

            if p[Query] == c[Query]:
                break  # same query, discard

            # Different queries — allow only good hits
            if p[EVal] == 0.0:
                if c[EVal] > 1e-20:
                    break
            elif (c[EVal] / p[EVal]) > 1e20:
                break
        else:
            picked.append(c)

    for p in picked:
        outFile.write(p[Original])

def main():
    if len(sys.argv) > 1:
        chrNames = sys.argv[1:]
    else:
        chrNames = [str(i) for i in range(1, 20)] + ['X']

    print("issues: 1e-20, 1e-3, 30, bugs in eval comparison logic.")
    print("...running %s ..." % sys.argv[0])

    try:
        os.makedirs('./gff/remove-overlap-same-query/')
    except:
        pass

    for chr in chrNames:
        print("...working on %s ..." % chr)

        inPath = './gff/ensembl-gene-masked/%s.ens.gene.masked' % chr
        outPath = './gff/remove-overlap-same-query/%s.same.query.removed.gff' % chr

        inFile = openOrFail(inPath, 'r')
        outFile = openOrFail(outPath, 'w')
        print("...open %s..." % inFile.name)
        print("...open %s..." % outFile.name)

        inFile.readline()  # skip header
        outFile.write('#query\tchr\tident\toverlap\tpositives\tgaps\tstrand\tquery_start\tquery_end\tquery_len\tmatch_start\tmatch_end\teval\tscore\n')

        cluster = []
        lastMatchEnd = 0

        for l in inFile:
            f = l.strip().split() + [l]
            f[MatchStart] = int(f[MatchStart])
            f[MatchEnd] = int(f[MatchEnd])
            f[EVal] = float(f[EVal])
            f[Score] = float(f[Score])

            if f[EVal] >= 1e-3:
                continue

            if not cluster:
                cluster = [f]
                lastMatchEnd = f[MatchEnd]
            elif f[MatchStart] <= lastMatchEnd:
                cluster.append(f)
                if f[MatchEnd] > lastMatchEnd: lastMatchEnd = f[MatchEnd]
            else:
                removeOnlySameQuery(cluster, outFile)
                cluster = [f]
                lastMatchEnd = f[MatchEnd]

        # Process last cluster
        if cluster:
            removeOnlySameQuery(cluster, outFile)

        inFile.close()
        outFile.close()

if __name__ == "__main__":
    main()
