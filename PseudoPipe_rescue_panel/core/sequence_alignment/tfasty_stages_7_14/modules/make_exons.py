#!/usr/bin/env python3
"""
Make Exons Module - Calculate disablement metrics for exon-level pseudogenes

Adapted from PseudoPipe's makeExons.py
Computes disablement statistics and creates pexon.gff/pexon.fa files.

Input:  polya/chr*.polya.1000.gff + step_3/chr*.fasta.clean.3.fa
Output: pexons/chr*.pexon.gff + pexons/chr*.pexon.fa
"""

import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple


class ExonMaker:
    """Create exon-level records with disablement metrics"""
    
    # Regex patterns for alignment marks
    ALIGNMENT_MARKS_RE = re.compile(r'[/\\Xx*]')
    ALIGNMENT_MARKS_NO_STAR_RE = re.compile(r'[/\\Xx]')
    ALIGNMENT_MARKS_NO_X_RE = re.compile(r'[/\\*]')
    MANY_DASHES_RE = re.compile(r'-{21,}')
    
    def __init__(self):
        """Initialize exon maker"""
        pass
    
    def cal_identity(self, s1: str, s2: str) -> int:
        """
        Calculate identical residues between two sequences
        
        Args:
            s1: Query sequence
            s2: Match sequence
            
        Returns:
            Number of identical residues
        """
        if not s1 or not s2:
            raise ValueError("String empty")
        
        if len(s1) != len(s2):
            raise ValueError("Strings have different length")
        
        return sum(1 for i in range(len(s1)) if s1[i] == s2[i])
    
    def check_disable(self, query_seq: str, match_seq: str) -> str:
        """
        Check disablement status of alignment
        
        The idea is to check the n-term and c-term ends of the alignment to exclude
        the suspicious low-confidence residues, and then check whether the high-confidence
        sequence contains any disablement. The high confidence alignment starts with 4 residues
        with over 2 identity, and also with 5 out of 10 identical residues. Long stretch of 
        insertions in the match_seq are also considered as low-confidence alignment.
        
        Args:
            query_seq: Query (parent protein) sequence
            match_seq: Match (pseudogene) sequence with marks (/\Xx* for frameshift/stop)
            
        Returns:
            '0': No disablement (high quality)
            'd': Minor disablement (lowercase)
            'D': Major disablement (uppercase)
        """
        leng = len(match_seq)
        
        # Quick check: if no alignment marks, no disablement
        if not self.ALIGNMENT_MARKS_RE.search(match_seq):
            return '0'
        
        leng_test = 5
        leng_test2 = 10
        
        # Find N-terminal high-confidence region
        pos_nterm = None
        for i in range(leng - leng_test2 + 1):
            ident = self.cal_identity(query_seq[i:i+leng_test], match_seq[i:i+leng_test])
            ident2 = self.cal_identity(query_seq[i:i+leng_test2], match_seq[i:i+leng_test2])
            
            if ident >= 2 and ident2 >= 5:
                pos_nterm = i + 3
                break
        
        # Find C-terminal high-confidence region
        pos_cterm = None
        for i in range(leng - 1, leng_test2 - 2, -1):
            ident = self.cal_identity(query_seq[i-leng_test+1:i+1], match_seq[i-leng_test+1:i+1])
            ident2 = self.cal_identity(query_seq[i-leng_test2+1:i+1], match_seq[i-leng_test2+1:i+1])
            
            if ident >= 2 and ident2 >= 5:
                pos_cterm = i - 3
                break
        
        # If can't find high-confidence regions, mark as disabled
        if pos_nterm is None or pos_cterm is None:
            return 'd'
        
        # Trim to high-confidence region
        query_seq = query_seq[pos_nterm:pos_cterm+1]
        match_seq = match_seq[pos_nterm:pos_cterm+1]
        
        # Remove long insertions (stretches of ≥21 dashes in query)
        pos_array = [m.span() for m in self.MANY_DASHES_RE.finditer(query_seq)]
        
        if pos_array:
            start = 0
            tmp_seq = ''
            for (gb, ge) in pos_array:
                tmp_seq += match_seq[start:gb]
                start = ge
            tmp_seq += match_seq[start:]
            match_seq = tmp_seq
        
        # Check for disablements in high-confidence region
        # TFASTY 3.4 change: check for /\* instead of /\Xx
        if self.ALIGNMENT_MARKS_NO_X_RE.search(match_seq):
            return 'D'
        
        return 'd'
    
    def process_file(self, polya_gff: str, clean3_fa: str,
                     output_gff: str, output_fa: str, chr_name: str) -> int:
        """
        Process polya GFF and clean3 FA to generate pexon files
        
        Args:
            polya_gff: Input GFF from Stage 12 (polya/*.polya.1000.gff)
            clean3_fa: Input FASTA from Stage 11c (step_3/*.fasta.clean.3.fa)
            output_gff: Output pexon GFF path
            output_fa: Output pexon FASTA path
            chr_name: Chromosome name
            
        Returns:
            Number of exons processed
        """
        print(f"Processing exons for chr{chr_name}...")
        print(f"  Input GFF: {polya_gff}")
        print(f"  Input FA:  {clean3_fa}")
        print(f"  Output GFF: {output_gff}")
        print(f"  Output FA:  {output_fa}")
        
        # Read polya GFF
        gff_hash = {}
        sorted_keys = []
        
        with open(polya_gff, 'r') as f:
            f.readline()  # Skip header
            
            for line in f:
                fields = line.strip().split('\t')
                
                # Parse polya.gff fields (18 fields)
                match_id = fields[7]
                sorted_keys.append(match_id)
                
                # Store as dict with field names
                gff_hash[match_id] = {
                    'chr': fields[0],
                    'chrom_start': fields[3],
                    'chrom_end': fields[4],
                    'strand': fields[5],
                    'query': fields[6],
                    'match_id': match_id,
                    'gene_id': fields[8],
                    'exon_rank': fields[9],
                    'num_of_exons': fields[10],
                    'unique_name': fields[11],
                    'query_start': fields[12],
                    'query_end': fields[13],
                    'query_len': fields[14],
                    'expect': fields[15],
                    'ident': fields[16],
                    'polya': fields[17],
                    # Calculate frac
                    'frac': f"{(int(fields[13]) - int(fields[12]) + 1) / int(fields[14]):.2f}",
                    'band': chr_name + 'NoBandData',  # Placeholder for cytogenetic band
                    # Initialize metrics (will be filled from FA)
                    'num_inserts': -1,
                    'num_deletes': -1,
                    'num_shifts': -1,
                    'num_stops': -1,
                    'disable': '',
                    'query_seq': '',
                    'match_seq': ''
                }
        
        print(f"  Read {len(gff_hash)} exons from GFF")
        
        # Read sequences from clean3.fa and calculate metrics
        with open(clean3_fa, 'r') as f:
            for line in f:
                if line.startswith('>'):
                    # Parse header: >match_id ...
                    match_id = line.strip().split()[0][1:]
                    
                    if match_id not in gff_hash:
                        # Skip sequences not in polya.gff
                        f.readline()
                        f.readline()
                        continue
                    
                    gff_match = gff_hash[match_id]
                    
                    # Read sequences
                    query_seq = f.readline().strip()
                    match_seq = f.readline().strip()
                    
                    gff_match['query_seq'] = query_seq
                    gff_match['match_seq'] = match_seq
                    
                    # Calculate metrics
                    gff_match['num_inserts'] = query_seq.count('-')
                    gff_match['num_deletes'] = match_seq.count('-')
                    gff_match['num_shifts'] = match_seq.count('\\') + match_seq.count('/')
                    gff_match['num_stops'] = match_seq.count('X') + match_seq.count('x') + match_seq.count('*')
                    
                    # Calculate disable status
                    gff_match['disable'] = self.check_disable(query_seq, match_seq)
        
        # Write output GFF
        with open(output_gff, 'w') as f:
            # Header (25 fields for pexon.gff)
            f.write('\t'.join([
                '#chr', 'pexon', 'pexon', 'band', 'chrom_start', 'chrom_end', 'strand',
                'query', 'match_id', 'gene_id', 'exon_rank', 'num_of_exons', 'unique_name',
                'query_start', 'query_end', 'query_len', 'frac', 'numInserts', 'numDeletes',
                'numShifts', 'numStops', 'expect', 'ident', 'polya', 'disable'
            ]) + '\n')
            
            # Write exons
            for match_id in sorted_keys:
                gff = gff_hash[match_id]
                f.write('\t'.join([
                    gff['chr'], 'exon', 'exon', gff['band'],
                    gff['chrom_start'], gff['chrom_end'], gff['strand'],
                    gff['query'], match_id, gff['gene_id'],
                    gff['exon_rank'], gff['num_of_exons'], gff['unique_name'],
                    gff['query_start'], gff['query_end'], gff['query_len'],
                    gff['frac'],
                    str(gff['num_inserts']), str(gff['num_deletes']),
                    str(gff['num_shifts']), str(gff['num_stops']),
                    gff['expect'], gff['ident'], gff['polya'], gff['disable']
                ]) + '\n')
        
        # Write output FASTA
        with open(output_fa, 'w') as f:
            for match_id in sorted_keys:
                gff = gff_hash[match_id]
                # FASTA header with all metadata
                f.write('  '.join([
                    f">{match_id}", gff['chr'], gff['strand'],
                    gff['chrom_start'], gff['chrom_end'], match_id,
                    gff['gene_id'], gff['query'], gff['unique_name'],
                    gff['query_start'], gff['query_end'], gff['query_len'],
                    gff['frac'],
                    str(gff['num_inserts']), str(gff['num_deletes']),
                    str(gff['num_shifts']), str(gff['num_stops']),
                    gff['expect'], gff['ident'], gff['polya'], gff['disable']
                ]) + '\n')
                f.write(gff['query_seq'] + '\n')
                f.write(gff['match_seq'] + '\n')
        
        print(f"  ✓ Created {len(gff_hash)} pexon records")
        return len(gff_hash)


if __name__ == '__main__':
    if len(sys.argv) < 6:
        print("Usage: make_exons.py <polya.gff> <clean3.fa> <output.gff> <output.fa> <chr>")
        sys.exit(1)
    
    maker = ExonMaker()
    num_exons = maker.process_file(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5])
    print(f"\nExon creation complete: {num_exons} exons")

