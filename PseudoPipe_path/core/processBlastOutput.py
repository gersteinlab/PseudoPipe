#!/usr/bin/env python3

# merges three zz processing steps:
#
# 1) reformat.sh
# 
# 2) extract-by-chr.pl
#
# 3) parse-rename-blastout.pl
#
# Notes:
#
# 1) (wip: Renaming now is from dddl_human to [P|Q].... form)
#
# 2) Final sorting is done through external sort command.

import os
import sys
import re
import subprocess
from enum import IntEnum

# ==============================================================
#  read in the TAB-deli BLAST output (from Nick C)
#  reformat it to the "old human" format so that
#  chr_start is always < $chr_end. Also introduce strand.
#  Then split into individual chromosomes
# =============================================================== [zz]

class BlastColumns(IntEnum):
    Query = 0
    Target = 1
    PctId = 2
    AlnLen = 3
    Mismatches = 4
    Gaps = 5
    QStart = 6
    QEnd = 7
    TStart = 8
    TEnd = 9
    EVal = 10
    Score = 11

def process_blast(query_file, blast_file_pattern, *blast_dirs):
    # read in query file and build a dictionary mapping a query to its aa length.
    queries = {}
    current_id = None
    current_seq = []
    
    with open(query_file) as f:
        for line in f:
            if line.startswith('>'):
                if current_id:
                    # the fasta iterator returns the array of lines for the next
                    # sequence. the first line is the def line, the rest (which
                    # include new line characters) hold the sequence.
                    queries[current_id] = {
                        'header': current_header,
                        'length': sum(len(l.rstrip('\r\n')) for l in current_seq)
                    }
                # def line looks like '>QueryID safsad fafs ...'
                current_id = line[1:].split()[0]
                current_header = line.strip()
                current_seq = []
            else:
                current_seq.append(line)
        
        # Add last sequence
        if current_id:
            queries[current_id] = {
                'header': current_header,
                'length': sum(len(l.rstrip('\r\n')) for l in current_seq)
            }

    print(f'Loaded {len(queries)} queries', file=sys.stderr)

    # now process blast output
    ofRe = re.compile(blast_file_pattern)
    blast_files = [os.path.join(d, f) for d in blast_dirs for f in os.listdir(d) if ofRe.match(f)]
    print(f'Processing {len(blast_files)} BLAST files...', file=sys.stderr)

    chrFiles = {}

    for bf in blast_files:
        with open(bf) as f:
            for line in f:
                line = line.rstrip('\r\n')  # Handle Windows line endings
                flds = line.split('\t')
                if len(flds) < 12:
                    print(f'Warning: Skipping malformed line: {line}', file=sys.stderr)
                    continue

                # throw out weak hits.
                try:
                    if float(flds[BlastColumns.EVal]) >= 1e-4:
                        continue
                except ValueError:
                    continue

                # assume + strand, but test.
                strand = '+'
                try:
                    if int(flds[BlastColumns.TStart]) > int(flds[BlastColumns.TEnd]):
                        strand = '-'
                        flds[BlastColumns.TStart], flds[BlastColumns.TEnd] = \
                            flds[BlastColumns.TEnd], flds[BlastColumns.TStart]
                except ValueError:
                    continue

                # use following to partition output by (chr X strand).
                chr = flds[BlastColumns.Target].split()[0]
                file_key = f"{chr}_{'P' if strand == '+' else 'M'}"
                data_strand = strand  # Keep original strand in data

                if file_key not in chrFiles:
                    chrFiles[file_key] = open(f"{file_key}_blastHits", 'w')
                    # generate a header line.
                    chrFiles[file_key].write('\t'.join([
                        '#query', 'chr', 'ident', 'overlap', 'del', 'insert', 'strand',
                        'query_start', 'query_end', 'query_len', 'chr_start', 'chr_end', 'eval', 'score'
                    ]) + '\n')

                # Get query info - with warning but NO skipping
                query_id = flds[BlastColumns.Query]
                if query_id not in queries:
                    print(f'Warning: Unknown query ID {query_id}', file=sys.stderr)
                    query_len = '0'  # Default like Python 2 version
                    query_header = f'>{query_id}'
                else:
                    query_len = str(queries[query_id]['length'])
                    query_header = queries[query_id]['header']

                # Reconstruct output format
                output_fields = (
                    flds[:BlastColumns.QStart] +  # Columns 0-5
                    [data_strand] +                # Insert strand
                    flds[BlastColumns.QStart:BlastColumns.TStart] +  # Columns 6-7
                    [query_len] +                  # Insert query_len
                    flds[BlastColumns.TStart:]     # Columns 8-11
                )
                chrFiles[file_key].write('\t'.join(output_fields) + '\n')

    # Close files
    for f in chrFiles.values():
        f.close()

    # why add 3 to these indices?: we add one to shift to one based
    # indexing used by sort, we add two to account for the fact we
    # insert strand and length columns before ChrStart, ChrEnd, and EVal
    cStartX = BlastColumns.TStart + 3
    EValX = BlastColumns.EVal + 3
    cEndX = BlastColumns.TEnd + 3

    # sort by chr start, then eval, then chr end (reversed, so longest
    # otherwise equal hit comes first).
    for file_key in chrFiles:
        os.system(f'sort -k {cStartX},{cStartX}n -k {EValX},{EValX}g -k {cEndX},{cEndX}nr {file_key}_blastHits -o {file_key}_blastHits.sorted')

if __name__ == '__main__':
    if len(sys.argv) < 4:
        print("Usage: processBlastOutput.py <query_fasta> <blast_file_regex> <blast_dirs...>")
        sys.exit(1)
    process_blast(sys.argv[1], sys.argv[2], *sys.argv[3:])
