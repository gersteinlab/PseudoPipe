#!/usr/bin/env python
"""
BLAST Output Processor - Adapted from PseudoPipe's processBlastOutput.py

Reorganizes raw BLAST output files by chromosome and strand.
This module preserves parent protein IDs (Query field) throughout processing.

Input: Raw BLAST output files from tblastn
Output: Per-chromosome, per-strand files sorted by genomic position
"""

import os
import re
from collections import defaultdict


class BlastProcessor:
    """Process and reorganize BLAST output files by chromosome and strand"""
    
    def __init__(self, protein_fasta, output_dir, evalue_cutoff=1e-4, skip_score_filtering=False):
        """
        Initialize BLAST processor
        
        Args:
            protein_fasta: Path to protein FASTA file (for query lengths)
            output_dir: Directory to write reorganized output files
            evalue_cutoff: E-value threshold (default: 1e-4, from PseudoPipe)
            skip_score_filtering: If True, skip E-value filtering (keep all hits)
        """
        self.protein_fasta = protein_fasta
        self.output_dir = output_dir
        self.evalue_cutoff = evalue_cutoff
        self.skip_score_filtering = skip_score_filtering
        
        # Read protein lengths from FASTA
        self.protein_lengths = self._read_protein_lengths()
        
        # Track missing proteins
        self.missing_proteins = set()
        
        # Ensure output directory exists
        os.makedirs(output_dir, exist_ok=True)
        
    def _read_protein_lengths(self):
        """
        Read protein sequences and calculate lengths
        
        Returns:
            dict: {protein_id: length}
        """
        lengths = {}
        current_id = None
        current_seq = []
        
        with open(self.protein_fasta, 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    # Save previous sequence
                    if current_id:
                        seq = ''.join(current_seq)
                        lengths[current_id] = len(seq)
                    
                    # Start new sequence
                    current_id = line[1:].split()[0]  # Extract ID (first word after >)
                    current_seq = []
                else:
                    current_seq.append(line)
            
            # Don't forget the last sequence
            if current_id:
                seq = ''.join(current_seq)
                lengths[current_id] = len(seq)
        
        return lengths
    
    def process_blast_files(self, blast_pattern, blast_dirs, filter_chromosomes=None):
        """
        Process BLAST output files and reorganize by chromosome/strand
        
        Args:
            blast_pattern: Regex pattern to match BLAST output files (e.g., 'split.*\\.Out')
            blast_dirs: List of directories containing BLAST output files
            filter_chromosomes: Optional list of chromosomes to keep (e.g., ['22', 'X'])
            
        Returns:
            dict: {(chr, strand): output_file_path}
        """
        # Find all matching BLAST files
        blast_files = []
        pattern = re.compile(blast_pattern)
        for blast_dir in blast_dirs:
            for filename in os.listdir(blast_dir):
                if pattern.match(filename):
                    blast_files.append(os.path.join(blast_dir, filename))
        
        print(f"Found {len(blast_files)} BLAST output files")
        
        # Open output files for each (chromosome, strand) combination
        chr_files = {}
        strand_map = {'+': 'P', '-': 'M'}
        
        # Process each BLAST file
        for blast_file in blast_files:
            # Removed verbose processing print
            
            with open(blast_file, 'r') as f:
                for line in f:
                    fields = line.strip().split('\t')
                    
                    # Validate line format (should have 12 fields)
                    if len(fields) != 12:
                        print(f"Warning: Skipping corrupt line with {len(fields)} fields")
                        continue
                    
                    # Parse fields (BLAST tabular format)
                    query = fields[0]       # Query protein ID
                    chrom = fields[1]       # Chromosome
                    ident = fields[2]       # Identity %
                    overlap = fields[3]     # Alignment length
                    deletes = fields[4]     # Deletions
                    inserts = fields[5]     # Insertions
                    query_start = fields[6] # Query start
                    query_end = fields[7]   # Query end
                    chr_start = fields[8]   # Chromosome start
                    chr_end = fields[9]     # Chromosome end
                    evalue = fields[10]     # E-value
                    score = fields[11]      # Bit score
                    
                    # Filter by E-value threshold (skip if skip_score_filtering is True)
                    if not self.skip_score_filtering and float(evalue) >= self.evalue_cutoff:
                        continue
                    
                    # Filter by chromosome if specified
                    if filter_chromosomes and chrom not in filter_chromosomes:
                        continue
                    
                    # Determine strand based on chromosome coordinates
                    strand = '+'
                    if int(chr_end) < int(chr_start):
                        strand = '-'
                        chr_start, chr_end = chr_end, chr_start  # Swap to ensure start < end
                    
                    # Get protein length
                    if query not in self.protein_lengths:
                        # Track missing protein (likely deprecated ID)
                        self.missing_proteins.add(query)
                        continue
                    query_len = str(self.protein_lengths[query])
                    
                    # Open output file for this (chromosome, strand) combination
                    key = (chrom, strand_map[strand])
                    if key not in chr_files:
                        output_path = os.path.join(self.output_dir, f"{chrom}_{strand_map[strand]}_blastHits")
                        chr_files[key] = open(output_path, 'w')
                        
                        # Write header
                        header = ['#query', 'chr', 'ident', 'overlap', 'del', 'insert', 'strand',
                                  'query_start', 'query_end', 'query_len', 'chr_start', 'chr_end',
                                  'eval', 'score']
                        chr_files[key].write('\t'.join(header) + '\n')
                    
                    # Write output line
                    output_fields = [
                        query, chrom, ident, overlap, deletes, inserts, strand,
                        query_start, query_end, query_len, chr_start, chr_end, evalue, score
                    ]
                    chr_files[key].write('\t'.join(output_fields) + '\n')
        
        # Close all output files
        output_files = {}
        for key, file_handle in chr_files.items():
            file_handle.close()
            output_files[key] = file_handle.name
        
        print(f"\nCreated {len(output_files)} chromosome/strand files")
        
        # Report missing proteins
        if self.missing_proteins:
            print(f"  Skipped {len(self.missing_proteins)} proteins not found in FASTA (likely deprecated IDs)")
            # Show a few examples
            examples = list(self.missing_proteins)[:3]
            print(f"    Examples: {', '.join(examples)}")
        
        # Sort each output file by chromosome start position, then E-value, then chr_end (reversed)
        # Note: Header line starts with # which naturally sorts to top in ASCII order
        # Output: filename.sorted (PseudoPipe keeps both files - downstream uses .sorted)
        print("\nSorting output files...")
        for key, filepath in output_files.items():
            # Sort by chr_start (col 11), eval (col 13), chr_end (col 12, reversed)
            # Matches PseudoPipe's processBlastOutput.py line 104-105
            # PseudoPipe outputs to .sorted and keeps both files
            sort_cmd = f'sort -k 11,11n -k 13,13g -k 12,12nr {filepath} > {filepath}.sorted'
            result = os.system(sort_cmd)
            if result != 0:
                print(f"Warning: Sort failed for {filepath} (exit code: {result})")
        
        print("BLAST processing complete!")
        return output_files


def main():
    """Example usage"""
    import sys
    
    if len(sys.argv) < 4:
        print("Usage: blast_processor.py <protein_fasta> <blast_pattern> <blast_dir1> [blast_dir2 ...]")
        print("Example: blast_processor.py proteins.fa 'split.*\\.Out' /path/to/blast_output/")
        sys.exit(1)
    
    protein_fasta = sys.argv[1]
    blast_pattern = sys.argv[2]
    blast_dirs = sys.argv[3:]
    
    processor = BlastProcessor(protein_fasta, output_dir='./blast_reorganized')
    output_files = processor.process_blast_files(blast_pattern, blast_dirs)
    
    print("\nOutput files:")
    for key, path in output_files.items():
        print(f"  {key}: {path}")


if __name__ == '__main__':
    main()

