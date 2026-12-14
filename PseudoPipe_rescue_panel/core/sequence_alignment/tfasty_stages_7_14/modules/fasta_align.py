#!/usr/bin/env python3
"""
FASTA Alignment Module - Adapted from PseudoPipe's fastaAlign.py

Runs tfasty36 alignment between extended genomic sequences and parent proteins.
Uses the TESTED implementation from tfasty36_parser.py, but SAVES log files.

Input: 
- gff/extended/chr*.extended.{gff,fa}
- Protein FASTA (parent sequences)

Output:
- fastaOut/chr*.fasta.align.log (tfasty36 output with -m 10 format)
- fastaOut/chr*_fx2seqId.p (pickle mapping seq_N → full match ID)
"""

import os
import sys
import pickle
from pathlib import Path
from tqdm import tqdm

# Import TfastyParser from same modules directory
sys.path.insert(0, str(Path(__file__).parent))
from tfasty36_parser import TfastyParser


class FastaAligner:
    """Run tfasty36 alignments and save log files"""
    
    def __init__(self, tfasty36_path='tfasty36'):
        """
        Initialize FASTA aligner
        
        Args:
            tfasty36_path: Path to tfasty36 executable (default: 'tfasty36' in PATH)
        """
        self.tfasty36_path = tfasty36_path
        # Use the TESTED TfastyParser from previous working pipeline
        self.tfasty_parser = TfastyParser(tfasty36_path=tfasty36_path)
    
    def load_protein_fasta(self, fasta_path):
        """
        Load protein sequences from FASTA file
        Uses EXACT same logic as tested 4_genome_wide_borderline.py
        
        Args:
            fasta_path: Path to protein FASTA file
            
        Returns:
            dict: {protein_id: sequence_string}
        """
        seqs = {}
        current_id = None
        current_seq = []
        
        with open(fasta_path, 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    # Save previous protein
                    if current_id:
                        seqs[current_id] = ''.join(current_seq)
                    
                    # Start new protein - extract ID (first word after >)
                    current_id = line[1:].split()[0]
                    current_seq = []
                else:
                    current_seq.append(line)
            
            # Don't forget last protein
            if current_id:
                seqs[current_id] = ''.join(current_seq)
        
        print(f"    Loaded {len(seqs)} proteins")
        return seqs
    
    def load_extended_fasta(self, extended_fa_path):
        """
        Load extended genomic sequences (from Stage 6)
        
        Args:
            extended_fa_path: Path to extended FASTA file
            
        Returns:
            dict: {match_id: (header, sequence)}
        """
        sequences = {}
        current_id = None
        current_header = None
        current_seq = []
        
        with open(extended_fa_path, 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    # Save previous sequence
                    if current_id:
                        sequences[current_id] = (current_header, ''.join(current_seq))
                    
                    # Start new sequence
                    current_header = line
                    # Extract match ID (first field in header)
                    # Format: >ENSP00000499342.1===21===5540049 21 + ...
                    fields = line[1:].split()
                    current_id = fields[0] if fields else None
                    current_seq = []
                else:
                    current_seq.append(line)
            
            # Save last sequence
            if current_id:
                sequences[current_id] = (current_header, ''.join(current_seq))
        
        return sequences
    
    def run_tfasty36_alignment(self, protein_seq, dna_seq, protein_id, dna_id):
        """
        Run a single tfasty36 alignment using the TESTED parser
        
        Args:
            protein_seq: Protein sequence (string)
            dna_seq: DNA sequence (string)
            protein_id: Protein identifier
            dna_id: DNA sequence identifier
            
        Returns:
            str: tfasty36 output, or None if failed
        """
        # Use the TESTED run_tfasty36 method from tfasty36_parser.py
        return self.tfasty_parser.run_tfasty36(
            protein_seq, dna_seq, protein_id, dna_id
        )
    
    def process_chromosome(self, chr_id, extended_gff_path, extended_fa_path, 
                          protein_fasta_path, output_log_path, output_pickle_path):
        """
        Process one chromosome: run tfasty36 for all extended sequences
        
        Args:
            chr_id: Chromosome ID
            extended_gff_path: Path to extended GFF file (to get match IDs)
            extended_fa_path: Path to extended FASTA file (genomic sequences)
            protein_fasta_path: Path to protein FASTA file
            output_log_path: Output .fasta.align.log path
            output_pickle_path: Output _fx2seqId.p path
            
        Returns:
            int: Number of alignments performed
        """
        print(f"Processing chr{chr_id} FASTA alignment...")
        
        # Load protein sequences
        print(f"  Loading protein sequences from {protein_fasta_path}...")
        protein_dict = self.load_protein_fasta(protein_fasta_path)
        print(f"    Loaded {len(protein_dict)} proteins")
        
        # Load extended genomic sequences
        print(f"  Loading extended sequences from {extended_fa_path}...")
        extended_dict = self.load_extended_fasta(extended_fa_path)
        print(f"    Loaded {len(extended_dict)} extended sequences")
        
        # Create mapping: seq_N → full match ID
        # PseudoPipe uses short IDs (seq_0, seq_1, ...) in tfasty36 to avoid ID truncation
        fx2seqId = {}
        seq_counter = 0
        
        # Open output log file (append mode to accumulate all alignments)
        # Delete old file first
        if os.path.exists(output_log_path):
            os.unlink(output_log_path)
        
        alignment_count = 0
        failed_count = 0
        missing_proteins = set()
        
        # Process each extended sequence with progress bar
        for match_id, (header, dna_seq) in tqdm(extended_dict.items(), 
                                                  desc="TFASTY36 alignments", 
                                                  unit="seq"):
            # Extract query protein ID from match_id
            # Format: ENSP00000499342.1===21===5540049
            query_id = match_id.split('===')[0]
            
            # Try lookup with full ID first, then without version
            # (protein_dict keys may or may not have versions)
            prot_seq = None
            if query_id in protein_dict:
                prot_seq = protein_dict[query_id]
            else:
                # Try without version (ENSP00000123456.1 → ENSP00000123456)
                query_id_base = query_id.split('.')[0] if '.' in query_id else query_id
                if query_id_base in protein_dict:
                    prot_seq = protein_dict[query_id_base]
                    query_id = query_id_base
            
            if not prot_seq:
                missing_proteins.add(query_id)
                continue
            
            # Create short ID for this alignment
            short_id = f'seq_{seq_counter}'
            fx2seqId[short_id] = match_id
            seq_counter += 1
            
            # Run tfasty36 alignment
            # Use query_id (already updated to base version if needed)
            alignment_output = self.run_tfasty36_alignment(
                prot_seq, dna_seq, query_id, short_id
            )
            
            if alignment_output:
                # Append to log file
                with open(output_log_path, 'a') as log_f:
                    log_f.write(alignment_output)
                alignment_count += 1
            else:
                failed_count += 1
        
        # Save fx2seqId mapping
        with open(output_pickle_path, 'wb') as pickle_f:
            pickle.dump(fx2seqId, pickle_f, protocol=pickle.HIGHEST_PROTOCOL)
        
        print(f"\n✓ TFASTY36 alignment complete!")
        print(f"  Successful: {alignment_count}")
        if failed_count > 0:
            print(f"  Failed: {failed_count}")
        if missing_proteins:
            print(f"  Missing proteins (likely deprecated IDs): {len(missing_proteins)}")
            # Show first few examples
            examples = list(missing_proteins)[:5]
            print(f"    Examples: {', '.join(examples)}")
        
        print(f"  Created: {output_log_path}")
        print(f"  Created: {output_pickle_path}")
        
        return alignment_count


if __name__ == '__main__':
    print("FastaAligner module loaded successfully")

