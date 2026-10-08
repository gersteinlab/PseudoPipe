#!/usr/bin/env python3

import os
import sys

cwd = os.path.dirname(os.path.realpath(sys.argv[0])) + os.sep

# Default to command-line arguments for chromosome names
chrNames = ' '.join(sys.argv[1:])

stages = [
    'filterEnsemblGene.py',
    'removeOverlapSameQuery.py',
    'mergeMatchesSameQuery.py',
    'removeOverlapAllQuery.py',
    'extendMatches.py',
    'fastaAlign.py',
    'parseFastaAlignment.py',
    'cleanupFasta1.py',
    'cleanupFasta2.py',
    'cleanupFasta3.py',
    'checkPolya.py',
    'makeExons.py',
    'makeGenes.py'
]

for s in stages:
    print(f'running {s}')
    cmd = f"{cwd}{s} {chrNames}"
    if os.system(cmd) != 0:
        print(f'failed during {s} stage.')
        sys.exit(1)

print('all processing completed.')
sys.exit(0)

