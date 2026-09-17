#!/usr/bin/env python3

import sys

def splitFasta(fileName, seqsPerSplit, splitName):
    with open(fileName) as f:
        seqCount = 0
        fileCount = 0
        of = open(splitName % fileCount, 'w')
        for l in f:
            if l.startswith('>'):
                if seqsPerSplit == seqCount:
                    seqCount = 0
                    of.close()
                    fileCount += 1
                    of = open(splitName % fileCount, 'w')
                seqCount += 1
            of.write(l)
        of.close()

if __name__ == '__main__':
    splitFasta(sys.argv[1], int(sys.argv[2]), sys.argv[3])

