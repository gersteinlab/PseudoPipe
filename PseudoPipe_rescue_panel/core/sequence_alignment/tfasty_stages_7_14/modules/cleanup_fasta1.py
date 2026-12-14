#!/usr/bin/env python3
"""
Cleanup FASTA 1 Module - Adapted from PseudoPipe's cleanupFasta1.py

Cleans up raw parsed FASTA alignments by:
1. Splitting matches at long gaps (≥20 aa / 60 nt)
2. Trimming dubious residues at both ends
3. Recalculating identity for each fragment

Input: step_3/chr*.fasta.raw.{gff,fa}
Output: step_3/chr*.fasta.clean.1.{gff,fa}
"""

import re
from pathlib import Path
from typing import List, Tuple, Dict


class FastaCleanup1:
    """Clean up raw FASTA alignments (first pass)"""
    
    def __init__(self, min_gap_width=20):
        """
        Args:
            min_gap_width: Minimum gap width (in aa) to trigger split (default: 20)
        """
        self.min_gap_width = min_gap_width
        self.gap_re = re.compile(r'(-{%d,})' % min_gap_width)
    
    def check_identity(self, s1: str, s2: str) -> int:
        """Count identical characters between two aligned sequences"""
        assert s1 and s2, 'Strings empty'
        assert len(s1) == len(s2), 'Strings have different length'
        return sum(c1 == c2 for c1, c2 in zip(s1, s2))
    
    def check_identity_overlap(self, s1: str, s2: str) -> Tuple[int, int]:
        """
        Count identical characters and overlapping positions
        
        Returns:
            (ident, overlap): identical count and positions where either has aa
        """
        assert s1 and s2, 'Strings empty'
        assert len(s1) == len(s2), 'Strings have different length'
        
        ident = 0
        overlap = 0
        for c1, c2 in zip(s1, s2):
            if c1 == c2:
                ident += 1
            # Alphabetic implies amino acid
            if c1.isalpha() or c2.isalpha():
                overlap += 1
        
        return ident, overlap
    
    def cleanup_alignment_ends(self, qSeq: str, mSeq: str, 
                                len1: int, minIdent1: int,
                                len2: int, minIdent2: int) -> Tuple[int, int]:
        """
        Find positions where alignment quality is acceptable
        
        Looks for leftmost and rightmost positions where:
        - len1 window has ≥ minIdent1 identical
        - len2 window has ≥ minIdent2 identical
        
        Args:
            len1: Short window (e.g., 5)
            minIdent1: Min identical in short window (e.g., 2)
            len2: Long window (e.g., 10)
            minIdent2: Min identical in long window (e.g., 5)
        
        Returns:
            (posNterm, posCterm): start and end positions, or (None, None)
        """
        leng = len(qSeq)
        posNterm = None
        posCterm = None
        
        # Find leftmost acceptable position
        for i in range(leng - len2):
            if (self.check_identity(qSeq[i:i+len1], mSeq[i:i+len1]) >= minIdent1 and
                self.check_identity(qSeq[i:i+len2], mSeq[i:i+len2]) >= minIdent2):
                posNterm = i
                break
        
        # Find rightmost acceptable position
        for i in range(leng, len2-1, -1):
            if (self.check_identity(qSeq[i-len1:i], mSeq[i-len1:i]) >= minIdent1 and
                self.check_identity(qSeq[i-len2:i], mSeq[i-len2:i]) >= minIdent2):
                posCterm = i
                break
        
        return posNterm, posCterm
    
    def cleanup_alignment(self, qSeq: str, mSeq: str) -> List[Tuple[int, int]]:
        """
        Clean up alignment by:
        1. Splitting at long gaps (≥ min_gap_width aa)
        2. Trimming dubious ends from each fragment
        
        Returns:
            List of (start, stop) positions for clean fragments (0-based)
        """
        # Split at long gaps
        start = 0
        pos = []
        for m in self.gap_re.finditer(qSeq):
            pos1, pos2 = m.span()
            
            # Skip shifts (frameshift markers)
            if pos1 > 0 and qSeq[pos1-1] in '\\/':
                pos1 -= 1
            if pos2 < len(qSeq) and qSeq[pos2] in '\\/':
                pos2 += 1
            
            pos.append((start, pos1))
            start = pos2
        
        pos.append((start, len(qSeq)))
        
        # Trim dubious regions from each fragment
        pos2 = []
        for start, stop in pos:
            # Require: 5 aa with ≥2 identical AND 10 aa with ≥5 identical
            posN, posC = self.cleanup_alignment_ends(
                qSeq[start:stop], mSeq[start:stop], 
                5, 2,  # Short window
                10, 5  # Long window
            )
            
            if posN is not None and posC is not None and posN < posC:
                pos2.append((posN + start, posC + start))
        
        return pos2
    
    def count_nts(self, aa_seq: str) -> int:
        """
        Count nucleotides in amino acid sequence
        
        Accounts for:
        - Regular aa: 3 nt each
        - Gaps (-): 0 nt
        - Forward frameshift (\): +1 nt
        - Backward frameshift (/): -1 nt
        """
        num_gaps = aa_seq.count('-')
        num_fwds = aa_seq.count('\\')
        num_bcks = aa_seq.count('/')
        
        return (len(aa_seq) - num_gaps - num_fwds - num_bcks) * 3 + num_fwds - num_bcks
    
    def process_file(self, input_gff: str, input_fa: str,
                     output_gff: str, output_fa: str) -> int:
        """
        Process raw FASTA alignments (cleanup pass 1)
        
        Returns:
            Number of clean fragments output
        """
        print(f"Processing {input_gff}...")
        
        # Load FASTA sequences
        fasta_hash = self._load_fasta(input_fa)
        
        # Process GFF records
        new_hash = {}
        with open(input_gff, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                
                fields = line.strip().split('\t')
                if len(fields) < 17:
                    continue
                
                # Parse fields from raw GFF (from parseFastaAlignment)
                match = {
                    'chr': fields[0],
                    'chrom_start': int(fields[3]),
                    'chrom_end': int(fields[4]),
                    'strand': fields[5],
                    'query': fields[6],
                    'match_id': fields[7],  # unique_name from extended
                    'unique_name': fields[10],
                    'query_start': int(fields[11]),
                    'query_end': int(fields[12]),
                    'query_len': int(fields[13]),
                    'expect': fields[14],
                    'score': fields[15],
                    'ident': fields[16]
                }
                
                # Get sequences
                if match['unique_name'] not in fasta_hash:
                    print(f"  Warning: {match['unique_name']} not found in FASTA")
                    continue
                
                query_seq, match_seq = fasta_hash[match['unique_name']]
                
                # Clean up alignment and get fragment coordinates
                new_coords = self.cleanup_alignment(query_seq, match_seq)
                
                # Process each clean fragment
                for frag_idx, (start, stop) in enumerate(new_coords):
                    # Adjust query coordinates (account for gaps)
                    new_q_start = match['query_start'] + (start - query_seq[:start].count('-'))
                    new_q_end = match['query_start'] + (stop - query_seq[:stop-1].count('-')) - 1
                    
                    # Adjust chromosome coordinates (account for gaps + frameshifts)
                    if match['strand'] == '+':
                        new_c_start = match['chrom_start'] + self.count_nts(match_seq[:start])
                        new_c_end = match['chrom_start'] + self.count_nts(match_seq[:stop]) - 1
                    else:
                        new_c_start = match['chrom_start'] + self.count_nts(match_seq[stop:])
                        new_c_end = match['chrom_start'] + self.count_nts(match_seq[start:]) - 1
                    
                    # Create fragment key
                    key = match['unique_name']
                    if len(new_coords) > 1:
                        key += f'.{frag_idx}'
                    
                    # Create gene_name (strip counter from match_id for downstream)
                    gene_name = match['match_id']
                    try:
                        # Keep only first two parts: ENSP===chr
                        gene_name = '==='.join(gene_name.split('===')[:2])
                    except:
                        pass
                    
                    # Extract fragment sequences
                    q_seq = query_seq[start:stop]
                    m_seq = match_seq[start:stop]
                    
                    # Recalculate identity
                    ident, overlap = self.check_identity_overlap(q_seq, m_seq)
                    ident_frac = ident / overlap if overlap > 0 else 0.0
                    
                    # Store fragment
                    new_hash[key] = {
                        'chr': match['chr'],
                        'chrom_start': new_c_start,
                        'chrom_end': new_c_end,
                        'strand': match['strand'],
                        'query': match['query'],
                        'gene_name': gene_name,
                        'unique_name': key,
                        'query_start': new_q_start,
                        'query_end': new_q_end,
                        'query_len': match['query_len'],
                        'expect': match['expect'],
                        'score': match['score'],
                        'ident': f'{ident_frac:.3f}',
                        'query_seq': q_seq,
                        'match_seq': m_seq
                    }
        
        # Sort by chrom_start (primary), then chrom_end descending (secondary)
        keys = sorted(new_hash.keys(), 
                      key=lambda k: (new_hash[k]['chrom_start'], -new_hash[k]['chrom_end']))
        
        # Write output GFF
        with open(output_gff, 'w') as f:
            f.write('\t'.join(['#chr', 'clean1', 'clean1', 'chrom_start', 'chrom_end', 'strand',
                              'query', 'gene_name', 'unique_name', 'query_start', 'query_end',
                              'query_len', 'expect', 'score', 'ident']) + '\n')
            for key in keys:
                r = new_hash[key]
                f.write('\t'.join([
                    r['chr'], 'clean1', 'clean1',
                    str(r['chrom_start']), str(r['chrom_end']), r['strand'],
                    r['query'], r['gene_name'], r['unique_name'],
                    str(r['query_start']), str(r['query_end']), str(r['query_len']),
                    r['expect'], r['score'], r['ident']
                ]) + '\n')
        
        # Write output FASTA
        with open(output_fa, 'w') as f:
            for key in keys:
                r = new_hash[key]
                f.write(f">{key}  clean1  clean1  {r['chrom_start']}  {r['chrom_end']}  "
                       f"{r['strand']}  {r['query']}  {r['gene_name']}  "
                       f"{r['query_start']}  {r['query_end']}  {r['query_len']}  "
                       f"{r['expect']}  {r['score']}  {r['ident']}\n")
                f.write(r['query_seq'] + '\n')
                f.write(r['match_seq'] + '\n')
        
        print(f"  Cleaned {len(keys)} fragments")
        return len(keys)
    
    def _load_fasta(self, fasta_file: str) -> Dict[str, Tuple[str, str]]:
        """Load FASTA file into dict: {id: (query_seq, match_seq)}"""
        fasta_hash = {}
        with open(fasta_file, 'r') as f:
            while True:
                header_line = f.readline()
                if not header_line:
                    break
                if not header_line.startswith('>'):
                    continue
                
                match_id = header_line.split()[0][1:]  # Remove '>'
                query_seq = f.readline().strip()
                match_seq = f.readline().strip()
                
                fasta_hash[match_id] = (query_seq, match_seq)
        
        return fasta_hash


if __name__ == '__main__':
    import sys
    if len(sys.argv) < 5:
        print("Usage: cleanup_fasta1.py <input.gff> <input.fa> <output.gff> <output.fa>")
        sys.exit(1)
    
    cleaner = FastaCleanup1()
    num_fragments = cleaner.process_file(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
    print(f"\nCleanup complete: {num_fragments} fragments")

