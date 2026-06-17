#!/usr/bin/env python3

##=========================================================================
## read in the BLAST parsed ouput for each chr, filter with the masks
## created from EnSembl annotation, remove those hits that overlap
## significantly with the masks [zz]

# Apparently this code (especially locateMatch) assumes that we will
# be handed matches in sorted order (and all matches have the same
# strandedness).

import os, sys

from openOrFail import openOrFail

## The index is passed in and out to exploit the ordering of mask locations
## That is, the next thing we look for will be no earlier than where we have
## already looked. A mask, roughly, corresponds to an exon.
def overlapMask(chrStart, chrEnd, index, maskStart, maskEnd):
    firstOverlapIndex = index
    overlap = 0
    while maskStart[index] <= chrEnd:
        if maskEnd[index] < chrStart:
            index += 1
            firstOverlapIndex = index
            continue

        if maskStart[index] >= chrStart and maskEnd[index] <= chrEnd: 
            return (firstOverlapIndex, 1)

        overlapStart = max([chrStart, maskStart[index]])
        overlapEnd = min([chrEnd, maskEnd[index]])
        if overlapEnd >= overlapStart: 
            overlap += overlapEnd - overlapStart + 1
        if overlap >= 30: 
            return (firstOverlapIndex, 1)

        index += 1
    return (firstOverlapIndex, 0)

# main
print("need to document overlap parameter (30) and dependency on mask array files.")

# get info for gene masks
envVars = [('BlastoutSortedTemplate', 1), ('ExonMaskFields', 0, '0 1'), ('ExonMaskTemplate', 1)]
for ev in envVars:
    (n, req) = ev[:2]
    v = os.getenv(n)
    if not v:
        if req:
            sys.stderr.write('Must set environment variable %s.\n' % n)
            sys.exit(1)
        else:
            v = ev[2]
            sys.stderr.write('Using default value "%s" for environment variable %s.\n' % (v, n))

    exec('%s="%s"' % (n, v))
    
maskFields = [int(e) for e in ExonMaskFields.split()]
print('mask fields', maskFields)

if len(sys.argv) > 1:
    chrNames = sys.argv[1:]
else:
    chrNames = [str(i) for i in range(1,20)] + ['X']

for chr in chrNames:
    # read in the ensembl gene mask file [zz]
    maskFile = openOrFail(ExonMaskTemplate % chr, 'r')

    # arrays to store the start and end of genes (after merging) [zz]
    # initialize to contain two 'virtual' exons at 0 and 1000000000000
    (maskStart, maskEnd) = ([0, 1000000000000], [0, 1000000000000])

    print('... start reading in mask file for %s ...' % chr)
    for l in maskFile:
        if '#' == l[0]: continue
        f = l[:-1].split('\t')
        (start, end) = [int(f[x]) for x in maskFields]
        assert start <= end, 'fatal error: mask_start %d > mask_end %d.\n' % (start, end)
        maskStart.insert(-1, start)
        maskEnd.insert(-1, end)

    maskFile.close()
    print('... finish reading in mask file for %s ...' % chr)

    inFile = openOrFail(BlastoutSortedTemplate % chr, 'r')

    try:    
        os.makedirs('./gff/ensembl-gene-masked')
    except: 
        pass

    outFile = openOrFail('./gff/ensembl-gene-masked/%s.ens.gene.masked' % chr, 'w')
    
    # copy the header
    header = inFile.readline()
    outFile.write(header)

    # figure out which columns hold data of interest. if naming scheme
    # changes, this will break --- arguably a "good thing".
    colNames = header.split()
    (ChrStart, ChrEnd, Strand) = (colNames.index('chr_start'), colNames.index('chr_end'), colNames.index('strand'))

    ## index of the mask array, declared here so we can keep track
    ## of the position in the mask arrays that we have come to [zz]
    index = 0
    for l in inFile:
        f = l.split()
        (chrStart, chrEnd) = (int(f[ChrStart]), int(f[ChrEnd]))

        (firstOverlapIndex, overlap) = overlapMask(chrStart, chrEnd, index, maskStart, maskEnd)
        if overlap == 0: 
            outFile.write(l)

        index = firstOverlapIndex

    outFile.close()
    inFile.close()
