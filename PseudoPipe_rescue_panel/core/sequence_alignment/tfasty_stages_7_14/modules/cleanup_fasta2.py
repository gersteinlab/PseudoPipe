#!/usr/bin/env python3
"""
Cleanup FASTA 2 Module - Adapted from PseudoPipe's cleanupFasta2.py

Removes overlapping fragments by selecting the best based on E-value and score.

Input: step_3/chr*.fasta.clean.1.{gff,fa}
Output: step_3/chr*.fasta.clean.2.{gff,fa}
"""

import re
from pathlib import Path
from typing import List, Dict, Tuple


class FastaCleanup2:
    """Clean up FASTA alignments (second pass) - remove overlaps"""
    
    def __init__(self, expect_cutoff=1e-6, overlap_threshold=30):
        """
        Args:
            expect_cutoff: Maximum E-value to keep (default: 1e-6)
            overlap_threshold: Minimum overlap (bp) to consider (default: 30)
        """
        self.expect_cutoff = expect_cutoff
        self.overlap_threshold = overlap_threshold
    
    def _overlaps(self, start1: int, end1: int, start2: int, end2: int) -> bool:
        """
        Check if two regions overlap by at least overlap_threshold bp
        
        PseudoPipe logic:
        - One fully contains the other, OR
        - End of one extends into other by ≥30 bp
        """
        # One contains the other
        if (end1 <= end2 and start1 >= start2) or (end1 >= end2 and start1 <= start2):
            return True
        
        # End1 overlaps start2
        if end1 <= end2 and end1 >= (start2 + self.overlap_threshold - 1):
            return True
        
        # End2 overlaps start1
        if end1 >= end2 and start1 <= (end2 - self.overlap_threshold - 1):
            return True
        
        return False
    
    def remove_by_expect(self, gff_hash: Dict[str, List], out_file) -> List[str]:
        """
        Remove overlapping matches, keeping best by E-value then score
        
        Returns:
            List of kept match IDs
        """
        # Sort by E-value (ascending), then score (descending)
        candidates = list(gff_hash.keys())
        
        # Sort by score (descending) - secondary (field 13)
        candidates.sort(key=lambda k: -float(gff_hash[k][13]))
        # Sort by E-value (ascending) - primary (field 12)
        candidates.sort(key=lambda k: float(gff_hash[k][12]))
        
        picked_hits = []
        
        for candidate in candidates:
            cand_data = gff_hash[candidate]
            c_start = cand_data[3]  # chrom_start
            c_end = cand_data[4]    # chrom_end
            
            # Check if overlaps with any already picked hit
            overlaps = False
            for picked_data in picked_hits:
                p_start = picked_data[3]
                p_end = picked_data[4]
                
                if self._overlaps(c_start, c_end, p_start, p_end):
                    overlaps = True
                    break
            
            if not overlaps:
                picked_hits.append(cand_data)
        
        # Write picked hits
        for picked in picked_hits:
            # Fields 0-2: chr, clean2, clean2
            # Fields 3-14: chrom_start through ident
            out_file.write('\t'.join([str(picked[i]) for i in range(15)]) + '\n')
        
        return [p[8] for p in picked_hits]  # Return unique_names
    
    def process_file(self, input_gff: str, input_fa: str,
                     output_gff: str, output_fa: str) -> int:
        """
        Process cleaned1 FASTA alignments (cleanup pass 2)
        
        Returns:
            Number of fragments kept
        """
        print(f"Processing {input_gff}...")
        
        # Write temporary unsorted GFF
        temp_gff = str(output_gff) + '.tmp'
        
        with open(input_gff, 'r') as in_f, open(temp_gff, 'w') as out_f:
            # Write header
            out_f.write('\t'.join([
                '#chr', 'clean2', 'clean2', 'chrom_start', 'chrom_end', 'strand',
                'query', 'gene_name', 'unique_name', 'query_start', 'query_end',
                'query_len', 'expect', 'score', 'ident'
            ]) + '\n')
            
            # Read first data line (skip header)
            in_f.readline()  # Skip header
            
            line = in_f.readline()
            if not line or line.startswith('#'):
                # Empty file
                print("  No data to process")
                Path(temp_gff).unlink()
                Path(output_gff).touch()
                Path(output_fa).touch()
                return 0
            
            # Parse first line and remaining lines uniformly
            gff_hash = {}
            last_chrom_end = None
            kept_count = 0

            all_lines = [line] + in_f.readlines()
            for line in all_lines:
                fields = line.strip().split('\t')
                if not fields or fields[0].startswith('#'):
                    continue
                fields[3] = int(fields[3])
                fields[4] = int(fields[4])

                if float(fields[12]) >= self.expect_cutoff:
                    continue

                fields[1] = fields[2] = 'clean2'

                if last_chrom_end is None:
                    gff_hash = {fields[8]: fields}
                    last_chrom_end = fields[4]
                elif fields[3] <= last_chrom_end:
                    gff_hash[fields[8]] = fields
                    if last_chrom_end < fields[4]:
                        last_chrom_end = fields[4]
                else:
                    kept_ids = self.remove_by_expect(gff_hash, out_f)
                    kept_count += len(kept_ids)

                    gff_hash = {fields[8]: fields}
                    last_chrom_end = fields[4]
            
            # Process last group
            if gff_hash:
                kept_ids = self.remove_by_expect(gff_hash, out_f)
                kept_count += len(kept_ids)

            if kept_count == 0:
                print("  No data passing E-value cutoff and overlap filter")
                Path(temp_gff).unlink()
                Path(output_gff).touch()
                Path(output_fa).touch()
                return 0
        
        # Sort by chrom_start
        import subprocess
        subprocess.run(f'sort -g -k 4 {temp_gff} > {output_gff}', 
                      shell=True, check=True)
        Path(temp_gff).unlink()
        
        # Load sorted GFF to get order
        gff_order = []
        gff_data = {}
        with open(output_gff, 'r') as f:
            f.readline()  # Skip header
            for line in f:
                fields = line.strip().split('\t')
                unique_name = fields[8]
                gff_order.append(unique_name)
                gff_data[unique_name] = fields
        
        # Load sequences from input FASTA
        fa_hash = self._load_fasta(input_fa)
        
        # Write output FASTA in sorted order
        with open(output_fa, 'w') as f:
            for unique_name in gff_order:
                if unique_name not in fa_hash:
                    print(f"  Warning: {unique_name} not found in FASTA")
                    continue
                
                fields = gff_data[unique_name]
                query_seq, match_seq = fa_hash[unique_name]
                
                # Write header
                f.write(f">{unique_name}  clean2  clean2  " +
                       f"{fields[3]}  {fields[4]}  {fields[5]}  {fields[6]}  " +
                       f"{fields[7]}  {fields[9]}  {fields[10]}  {fields[11]}  " +
                       f"{fields[12]}  {fields[13]}  {fields[14]}\n")
                f.write(query_seq + '\n')
                f.write(match_seq + '\n')
        
        print(f"  Kept {kept_count} non-overlapping fragments")
        return kept_count
    
    def _load_fasta(self, fasta_file: str) -> Dict[str, Tuple[str, str]]:
        """Load FASTA file into dict: {id: (query_seq, match_seq)}"""
        fa_hash = {}
        match_tag_re = re.compile(r'^>(\S+)\s+')
        
        with open(fasta_file, 'r') as f:
            for line in f:
                mo = match_tag_re.match(line)
                if not mo:
                    continue
                
                match_id = mo.group(1)
                query_seq = f.readline().strip()
                match_seq = f.readline().strip()
                
                fa_hash[match_id] = (query_seq, match_seq)
        
        return fa_hash


if __name__ == '__main__':
    import sys
    if len(sys.argv) < 5:
        print("Usage: cleanup_fasta2.py <input.gff> <input.fa> <output.gff> <output.fa>")
        sys.exit(1)
    
    cleaner = FastaCleanup2()
    num_kept = cleaner.process_file(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
    print(f"\nCleanup pass 2 complete: {num_kept} fragments kept")

