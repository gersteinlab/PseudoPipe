#!/usr/bin/env python3
"""
Extend Matches - Adapted from PseudoPipe's extendMatches.py

Extends match regions on both sides to cover the full query protein length + buffer.
Extracts genomic sequences and creates both GFF and FASTA files.

Input: Filtered GFF files (all.query.removed.gff)
Output: Extended GFF + FASTA files
"""

import os
import sys
from pathlib import Path


class MatchExtender:
    """Extend matches and extract genomic sequences"""
    
    def __init__(self, genome_dir, extension_buffer=60):
        """
        Initialize match extender
        
        Args:
            genome_dir: Directory containing chromosome FASTA files
            extension_buffer: Buffer to add on each side (default: 60bp, ~20aa)
        """
        self.genome_dir = Path(genome_dir)
        self.extension_buffer = extension_buffer
        self.chr_sequences = {}  # Cache for chromosome sequences
    
    def _load_chromosome(self, chr_id):
        """
        Load chromosome sequence from FASTA file
        
        Args:
            chr_id: Chromosome ID (e.g., '21', 'X')
        
        Returns:
            str: Chromosome sequence (uppercase)
        """
        if chr_id in self.chr_sequences:
            return self.chr_sequences[chr_id]
        
        # Try different naming patterns and directories
        possible_paths = [
            self.genome_dir / 'chromosomes' / f"Homo_sapiens.GRCh38.dna.chromosome.{chr_id}.fa",
            self.genome_dir / f"Homo_sapiens.GRCh38.dna.chromosome.{chr_id}.fa",
            self.genome_dir / 'chromosomes' / f"chr{chr_id}.fa",
            self.genome_dir / f"chr{chr_id}.fa",
            self.genome_dir / f"{chr_id}.fa"
        ]
        
        chr_file = None
        for candidate in possible_paths:
            if candidate.exists():
                chr_file = candidate
                break
        
        if not chr_file:
            raise FileNotFoundError(f"Could not find chromosome {chr_id} FASTA in {self.genome_dir}")
        
        print(f"  Loading chromosome {chr_id} from {chr_file.name}...")
        
        # Read FASTA file
        sequence_lines = []
        with open(chr_file, 'r') as f:
            for line in f:
                if line.startswith('>'):
                    continue  # Skip header
                sequence_lines.append(line.strip().upper())
        
        sequence = ''.join(sequence_lines)
        self.chr_sequences[chr_id] = sequence
        
        print(f"    Loaded {len(sequence):,} bp")
        return sequence
    
    def _extract_sequence(self, chr_seq, start, end, strand):
        """
        Extract sequence from chromosome
        
        Args:
            chr_seq: Chromosome sequence string
            start: Start position (1-based)
            end: End position (1-based, inclusive)
            strand: '+' or '-'
        
        Returns:
            str: Extracted sequence
        """
        # Convert to 0-based indexing
        start_idx = max(0, start - 1)
        end_idx = min(len(chr_seq), end)
        
        seq = chr_seq[start_idx:end_idx]
        
        if strand == '-':
            # Reverse complement
            complement = str.maketrans('ATCG', 'TAGC')
            seq = seq.translate(complement)[::-1]
        
        return seq
    
    def process_file(self, input_gff, output_gff, output_fa, chr_id):
        """
        Process GFF file: extend matches and extract sequences
        
        Args:
            input_gff: Path to input GFF file
            output_gff: Path to output extended GFF file
            output_fa: Path to output FASTA file
            chr_id: Chromosome ID
        
        Returns:
            int: Number of extended matches
        """
        print(f"Processing {input_gff}...")
        
        # Read input GFF
        matches = []
        with open(input_gff, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                
                fields = line.strip().split('\t')
                if len(fields) < 16:
                    continue
                
                # Exon-level GFF format (from removeOverlapAllQuery output)
                # Fields: chr, merged, merged, chrom_start, chrom_end, strand, 
                #         query, match_id, exonRank, num_of_exons, unique_name,
                #         query_start, query_end, query_len, expect, score
                match = {
                    'f1': fields[0],               # chr
                    'f2': fields[1],               # merged
                    'f3': fields[2],               # merged
                    'chrom_start': int(fields[3]), # chrom_start
                    'chrom_end': int(fields[4]),   # chrom_end
                    'strand': fields[5],           # strand
                    'query': fields[6],            # query
                    'match_id': fields[7],         # match_id
                    'exon_rank': int(fields[8]),   # exonRank
                    'num_exons': int(fields[9]),   # num_of_exons
                    'unique_name': fields[10],     # unique_name
                    'query_start': int(fields[11]), # query_start
                    'query_end': int(fields[12]),  # query_end
                    'query_len': int(fields[13]),  # query_len
                    'expect': fields[14],          # expect
                    'score': fields[15]            # score
                }
                matches.append(match)
        
        print(f"  Read {len(matches)} matches")
        
        if not matches:
            # Create empty outputs
            Path(output_gff).touch()
            Path(output_fa).touch()
            return 0
        
        # Load chromosome sequence
        chr_seq = self._load_chromosome(chr_id)
        chr_len = len(chr_seq)
        
        # Process each match: extend and extract sequence
        extended_matches = []
        sequences = []
        
        for match in matches:
            # Calculate extension
            # Extend to cover full query protein length (×3 for codon) + buffer
            query_len_nt = match['query_len'] * 3
            current_len = match['chrom_end'] - match['chrom_start'] + 1
            
            # Calculate how much to extend on each side
            total_needed = query_len_nt + 2 * self.extension_buffer
            extension_needed = max(0, total_needed - current_len)
            extend_each_side = extension_needed // 2
            
            # Apply extension
            new_start = max(1, match['chrom_start'] - extend_each_side)
            new_end = min(chr_len, match['chrom_end'] + extend_each_side)
            
            # Extract sequence
            seq = self._extract_sequence(chr_seq, new_start, new_end, match['strand'])
            
            # Update match with new coordinates
            match['extended_start'] = new_start
            match['extended_end'] = new_end
            match['sequence'] = seq
            
            extended_matches.append(match)
            sequences.append((match['unique_name'], seq))  # Use unique_name to match GFF
        
        # Write extended GFF
        with open(output_gff, 'w') as f:
            for match in extended_matches:
                fields = [
                    match['f1'], match['f2'], match['f3'],
                    str(match['extended_start']), str(match['extended_end']),
                    match['strand'], match['query'], match['match_id'],
                    str(match['exon_rank']), str(match['num_exons']),
                    match['unique_name'],
                    str(match['query_start']), str(match['query_end']),
                    str(match['query_len']), match['expect'], match['score']
                ]
                f.write('\t'.join(fields) + '\n')
        
        # Write FASTA
        with open(output_fa, 'w') as f:
            for match_id, seq in sequences:
                f.write(f">{match_id}\n")
                # Write sequence in 60-character lines
                for i in range(0, len(seq), 60):
                    f.write(seq[i:i+60] + '\n')
        
        print(f"  Extended {len(extended_matches)} matches")
        print(f"  Wrote GFF: {output_gff}")
        print(f"  Wrote FASTA: {output_fa}")
        
        return len(extended_matches)


def main():
    """Example usage"""
    if len(sys.argv) < 5:
        print("Usage: extend_matches.py <input.gff> <output.gff> <output.fa> <chr_id> <genome_dir>")
        sys.exit(1)
    
    input_gff = sys.argv[1]
    output_gff = sys.argv[2]
    output_fa = sys.argv[3]
    chr_id = sys.argv[4]
    genome_dir = sys.argv[5] if len(sys.argv) > 5 else "/path/to/genome"
    
    extender = MatchExtender(genome_dir)
    num_extended = extender.process_file(input_gff, output_gff, output_fa, chr_id)
    
    print(f"\nExtended {num_extended} matches")


if __name__ == '__main__':
    main()

