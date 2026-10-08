#!/usr/bin/env python3

# Old filename from legacy PseudoPipe: extractKPExonLocations-Aug2016.py 

import sys
import os

# Ensembl files not longer end with .table, but if you need to work with an older set, you can specify that suffix here.
# old TableSuffix = '.table'
TableSuffix = ''

# First get a list of known peptides (file name given in argv[1])
def check_file_exists(filename):
    if not os.path.exists(filename):
        raise FileNotFoundError(f"Error: Required file '{filename}' not found.")

# Check for required files
required_files = [
    'translation_stable_id.txt', 'translation.txt',
    'exon_transcript.txt', 'exon.txt', 'seq_region.txt'
]

for file in required_files:
    check_file_exists(file)

peps = [l.split()[0][1:] for l in open(sys.argv[1]) if '>' == l[0]]

# Build a table that maps pep (aka 'translation') stable ids to internal ids
tlsid2tlid = {}
with open('translation_stable_id.txt' + TableSuffix) as f:
    for line in f:
        r = line.strip().split('\t')
        tlsid2tlid.setdefault(r[1], []).append(r[0])

probs = [k for k, v in tlsid2tlid.items() if len(v) > 1]
if probs:
    print('translation stable to translation internal is one to many!: ' + str(probs))

# Build a table that maps translation ids to transcript ids
tlid2trid = {}
with open('translation.txt' + TableSuffix) as f:
    for line in f:
        r = line.strip().split('\t')
        tlid2trid[r[0]] = r[1]

# Compose these to build a table of known pep transcripts
kptrids = {}
for p in peps:
    pep_id = (p.split("."))[0]
    if pep_id in tlsid2tlid:
        tlid = tlsid2tlid[pep_id][0]
        if tlid in tlid2trid:
            kptrids[tlid2trid[tlid]] = 1

# Build a table of exons that are part of a known pep transcript
kpex = {}
with open('exon_transcript.txt' + TableSuffix) as f:
    for line in f:
        r = line.strip().split('\t')
        if r[1] in kptrids:
            kpex[r[0]] = 1

# Build a list of exon location data for exons in the known pep exon list
kplocs = []
with open('exon.txt' + TableSuffix) as f:
    for line in f:
        r = line.strip().split('\t')
        if r[0] in kpex:
            kplocs.append(r + [line])

# Collate by chromosome (well, sequence region id)
kplocsBySRS = {}
for r in kplocs:
    kplocsBySRS.setdefault(r[1], []).append(r)

# Sort function for exon locations
def cmpExLocKey(r):
    return (int(r[2]), int(r[3]))  # Sort first by start position, then by end

for v in kplocsBySRS.values():
    v.sort(key=cmpExLocKey)

# Build a map from seq region internal id to name for "coord system" 1 (chromosome-ish) entries in the seq_region table
srid2name = {}
with open('seq_region.txt' + TableSuffix) as f:
    for line in f:
        r = line.strip().split('\t')
        srid2name[r[0]] = r[1]

# Dump locations in sorted order by chromosome and strand
for k, v in kplocsBySRS.items():
    filename = f'chr{srid2name.get(k, "unknown")}_exLocs'
    with open(filename, 'w') as f:
        f.writelines([r[-1] for r in v])

