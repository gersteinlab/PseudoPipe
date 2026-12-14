#!/usr/bin/env python3
"""
Check PolyA Module - Adapted from PseudoPipe's checkPolya.py

Detects polyA tails and polyA signals in 3' downstream sequences.
Indicators of retrotransposition events.

Input: step_3/chr*.fasta.clean.3.{gff,fa}
Output: polya/chr*.polya.1000.{gff,fa}
"""

import mmap
import os
import re
from pathlib import Path
from typing import Tuple, Dict


# PolyA signal patterns
SIGNAL_RE = re.compile(r'AATAAA|ATTAAA|CATAAA|AATATA')
POLYA_WINDOW = 1000  # Length of nt searched for polyA tail

# Complement translation table
COMPLEMENT_TRANS = str.maketrans('acgtACGT', 'tgcaTGCA')


class PolyAChecker:
    """Check for polyA tails in downstream sequences"""
    
    def __init__(self, polya_window: int = POLYA_WINDOW):
        """
        Args:
            polya_window: Length of sequence to check (default: 1000 bp)
        """
        self.polya_window = polya_window
    
    def check_polya(self, seq: str) -> Tuple[int, int, int, str, int]:
        """
        Determine the polyA class: 0, 1, 2, or 3
        
        PolyA Classification:
        - Class 0: No polyA tail (< 30 A's in any 50bp window)
        - Class 1: Strong evidence (polyA signal < 50bp upstream of tail)
        - Class 2: Moderate evidence (polyA signal 50-100bp upstream)
        - Class 3: Weak evidence (polyA signal > 100bp or no signal)
        
        Args:
            seq: Downstream sequence to check
            
        Returns:
            (kind, maxCount, maxPos, maxStr, signalPos)
            - kind: polyA class (0-3)
            - maxCount: Max A's in any 50bp window
            - maxPos: Position of max A window
            - maxStr: The 50bp sequence with max A's
            - signalPos: Position of polyA signal (if found)
        """
        seq = seq.upper()
        
        # Find 50bp window with maximum A count
        max_count = 0
        max_pos = 0
        max_str = ''
        
        for i in range(len(seq) - 50 + 1):
            frag = seq[i:i+50]
            count = frag.count('A')
            if count > max_count:
                max_count = count
                max_pos = i
                max_str = frag
        
        # Classify based on A count and signal presence
        signal_pos = 0
        if max_count < 30:
            kind = 0  # No polyA tail
        else:
            # Search for polyA signal upstream of tail (reverse search)
            upstream_seq = seq[max_pos-1::-1]
            mo = SIGNAL_RE.search(upstream_seq)
            if mo:
                signal_pos = mo.span()[0]
                if signal_pos < 50:
                    kind = 1  # Strong evidence
                elif signal_pos <= 100:
                    kind = 2  # Moderate evidence
                else:
                    kind = 3  # Weak evidence (signal far)
            else:
                kind = 3  # Weak evidence (no signal)
        
        return (kind, max_count, max_pos, max_str, signal_pos)
    
    def seq_slice(self, chr_map: mmap.mmap, start: int, stop: int,
                  first_line: int, line_len: int) -> str:
        """
        Extract sequence slice from memory-mapped chromosome file
        
        Args:
            chr_map: Memory-mapped chromosome file
            start: Start position (1-based, inclusive)
            stop: Stop position (1-based, inclusive)
            first_line: Byte position of first data line
            line_len: Line length (excluding newline)
            
        Returns:
            Sequence string
        """
        # Handle reversed intervals
        if stop < start:
            start, stop = stop, start
        
        # Convert to 0-based
        start -= 1
        stop -= 1
        seq_len = (stop - start) + 1
        
        if seq_len <= 1:
            print(f"  Warning: Short slice {start} {stop} {seq_len}")
            return ''
        
        # Calculate file position
        lines, offset = divmod(start, line_len)
        chr_map.seek(first_line + lines * (line_len + 1) + offset)
        
        # Read sequence
        seq = ''
        while len(seq) < seq_len:
            line = chr_map.readline()
            if not line:
                break
            seq += line.decode('ascii')[:-1]  # Remove newline
        
        return seq[:seq_len]
    
    def process_file(self, input_gff: str, input_fa: str,
                     output_gff: str, output_fa: str,
                     chr_name: str, genome_dir: Path) -> int:
        """
        Process cleaned3 FASTA alignments (check polyA tails)
        
        Args:
            input_gff: Input GFF from Stage 11c
            input_fa: Input FASTA from Stage 11c (not used)
            output_gff: Output GFF path
            output_fa: Output FASTA path
            chr_name: Chromosome name (e.g., '21')
            genome_dir: Path to genome FASTA directory
            
        Returns:
            Number of fragments processed
        """
        print(f"Processing {input_gff}...")
        
        # Load chromosome sequence (memory-mapped)
        chr_map, first_line, line_len, chr_len = self._load_chromosome(chr_name, genome_dir)
        
        # Read GFF
        gff_hash = {}
        sorted_ids = []
        
        with open(input_gff, 'r') as f:
            f.readline()  # Skip header
            
            last_chrom_start = 0
            for line in f:
                fields = line.strip().split('\t')
                
                # Fields: chr, clean3, clean3, chrom_start, chrom_end, strand,
                #         query, match_id, gene_id, exon_rank, num_of_exons, unique_name,
                #         query_start, query_end, query_len, expect, ident
                
                match_id = fields[7]
                chrom_start = int(fields[3])
                
                # Verify sorted order
                if chrom_start < last_chrom_start:
                    raise ValueError(f"GFF not sorted by chrom_start: {line}")
                last_chrom_start = chrom_start
                
                gff_hash[match_id] = {
                    'line': line.strip(),
                    'chrom_start': int(fields[3]),
                    'chrom_end': int(fields[4]),
                    'strand': fields[5],
                    'query_start': fields[12],
                    'query_end': fields[13],
                    'query_len': fields[14]
                }
                sorted_ids.append(match_id)
        
        # Write output files
        with open(output_gff, 'w') as gff_out, open(output_fa, 'w') as fa_out:
            # Write GFF header
            gff_out.write('\t'.join([
                '#chr', 'polya', 'polya', 'chrom_start', 'chrom_end', 'strand',
                'query', 'match_id', 'gene_id', 'exon_rank', 'num_of_exons',
                'unique_name', 'query_start', 'query_end', 'query_len',
                'expect', 'ident', 'polya'
            ]) + '\n')
            
            # Process each match
            num_ids = len(sorted_ids)
            for i in range(num_ids):
                match_id = sorted_ids[i]
                gff = gff_hash[match_id]
                
                # Determine check window based on strand
                if gff['strand'] == '+':
                    check_start = min(gff['chrom_end'] + 1, chr_len)
                    check_stop = min(check_start + self.polya_window - 1, chr_len)
                    
                    # Limit to next match if nearby
                    if (i + 1) < num_ids:
                        next_start = gff_hash[sorted_ids[i+1]]['chrom_start']
                        if next_start <= check_stop:
                            check_stop = max(next_start - 1, 1)
                    
                    seq = self.seq_slice(chr_map, check_start, check_stop, first_line, line_len)
                else:
                    check_stop = max(gff['chrom_start'] - 1, 1)
                    check_start = max(check_stop - self.polya_window + 1, 1)
                    
                    # Limit to previous match if nearby
                    if i > 0:
                        prev_end = gff_hash[sorted_ids[i-1]]['chrom_end']
                        if prev_end >= check_start:
                            check_start = min(prev_end + 1, chr_len)
                    
                    seq = self.seq_slice(chr_map, check_start, check_stop, first_line, line_len)
                    seq = seq[::-1]  # Reverse
                
                # Reverse complement
                seq = seq.translate(COMPLEMENT_TRANS)
                
                # Check for polyA
                (kind, max_count, max_pos, max_str, signal_pos) = self.check_polya(seq)
                
                # Write FASTA
                fa_out.write('\t'.join([
                    f'>{match_id}',
                    str(gff['chrom_start']), str(gff['chrom_end']), gff['strand'],
                    gff['query_start'], gff['query_end'], gff['query_len'],
                    str(check_start), str(check_stop), str(check_stop - check_start + 1),
                    str(max_count), str(max_pos), max_str, str(signal_pos), str(kind)
                ]) + '\n')
                fa_out.write(seq + '\n')
                
                # Write GFF
                gff_out.write(gff['line'].replace('clean3', 'polya') + '\t' + str(kind) + '\n')
        
        chr_map.close()
        
        print(f"  Processed {len(sorted_ids)} matches")
        return len(sorted_ids)
    
    def _load_chromosome(self, chr_id: str, genome_dir: Path) -> Tuple[mmap.mmap, int, int, int]:
        """
        Load chromosome FASTA with memory mapping
        
        Returns:
            (chr_map, first_line, line_len, chr_len)
        """
        # Try multiple possible paths
        possible_paths = [
            genome_dir / 'chromosomes' / f"Homo_sapiens.GRCh38.dna.chromosome.{chr_id}.fa",
            genome_dir / f"Homo_sapiens.GRCh38.dna.chromosome.{chr_id}.fa",
            genome_dir / 'chromosomes' / f"chr{chr_id}.fa",
            genome_dir / f"chr{chr_id}.fa",
            genome_dir / f"{chr_id}.fa"
        ]
        
        chr_file = None
        for path in possible_paths:
            if path.exists():
                chr_file = path
                break
        
        if not chr_file:
            raise FileNotFoundError(f"Could not find chromosome {chr_id} FASTA in {genome_dir}")
        
        print(f"  Loading chromosome from: {chr_file}")
        
        # Memory map the file
        fd = os.open(str(chr_file), os.O_RDONLY)
        file_len = os.fstat(fd).st_size
        chr_map = mmap.mmap(fd, file_len, prot=mmap.PROT_READ)
        
        # Find line length (skip header)
        chr_map.readline()
        first_line = chr_map.tell()
        chr_map.readline()
        second_line = chr_map.tell()
        line_len = second_line - first_line - 1
        
        # Calculate chromosome length (exclude header and newlines)
        chr_len = file_len - first_line
        chr_len = chr_len - (chr_len + line_len) // (line_len + 1)
        
        return (chr_map, first_line, line_len, chr_len)


if __name__ == '__main__':
    import sys
    if len(sys.argv) < 6:
        print("Usage: check_polya.py <input.gff> <input.fa> <output.gff> <output.fa> <chr> <genome_dir>")
        sys.exit(1)
    
    checker = PolyAChecker()
    num_kept = checker.process_file(
        sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4],
        sys.argv[5], Path(sys.argv[6])
    )
    print(f"\nPolyA check complete: {num_kept} fragments processed")

