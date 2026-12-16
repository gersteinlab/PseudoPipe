#!/usr/bin/env python3

"""Split a protein FASTA into chunks of roughly equal RESIDUE count.

Splitting by sequence count assumes every query costs the same to search. It
does not: tblastn time scales with query length, so a chunk that happens to
hold a very long protein costs several times one holding only short ones. On
the Ensembl 114 human proteome, splitting 123,887 queries 360 ways by count
gave chunks of 30,587 to 570,590 residues -- an 18.7-fold spread -- and since
the chunks run in parallel, the slowest one set the elapsed time of the whole
BLAST stage. Balancing by residues instead reduces that spread to 1.5-fold.

The command line is unchanged: <fasta> <seqsPerSplit> <splitName>.
`seqsPerSplit` is now used only to derive how many chunks to produce,
ceil(nSeq / seqsPerSplit), so callers and output filenames are unaffected.
Chunks hold a variable number of sequences by design.
"""

import sys


def scanLengths(fileName):
    """Residue count of each record, in file order, plus the total."""
    lengths = []
    with open(fileName) as f:
        for l in f:
            if l.startswith('>'):
                lengths.append(0)
            elif lengths:
                lengths[-1] += len(l.strip())
    return lengths, sum(lengths)


def splitFasta(fileName, seqsPerSplit, splitName):
    lengths, total = scanLengths(fileName)
    nSeq = len(lengths)
    if nSeq == 0:
        open(splitName % 0, 'w').close()
        return
    nChunks = max(1, -(-nSeq // seqsPerSplit))
    target = total / nChunks

    with open(fileName) as f:
        fileCount = 0
        idx = -1
        acc = 0
        of = open(splitName % fileCount, 'w')
        for l in f:
            if l.startswith('>'):
                idx += 1
                # Move to the next chunk once this one has reached its share of
                # the residues. Every chunk keeps at least one record, and the
                # agreed chunk count is never exceeded.
                if idx > 0 and acc >= target * (fileCount + 1) \
                        and fileCount < nChunks - 1 \
                        and nSeq - idx > nChunks - 1 - fileCount:
                    of.close()
                    fileCount += 1
                    of = open(splitName % fileCount, 'w')
                acc += lengths[idx]
            of.write(l)
        of.close()

    # Callers glob split*, so the chunk count must be stable even when the
    # input is too small to fill every chunk.
    while fileCount < nChunks - 1:
        fileCount += 1
        open(splitName % fileCount, 'w').close()


if __name__ == '__main__':
    splitFasta(sys.argv[1], int(sys.argv[2]), sys.argv[3])
