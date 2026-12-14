#!/usr/bin/env python
"""
TFASTY36 Parser Module

Parses tfasty36 output to extract:
- Identity and similarity scores
- Coverage (aligned length / protein length)
- Reconstructed protein sequence (with stop codons and frameshifts)
- Alignment features (gaps, frameshifts, stop codons)

This parser uses the WORKING regex-based approach from 4_borderline_pseudogene_pipeline.py,
NOT PseudoPipe's older pfpo2.py parser.
"""

import re
import subprocess
import os
from typing import Dict, Optional, Tuple


class TfastyParser:
    """Parse tfasty36 output and calculate identity/coverage"""
    
    def __init__(self, tfasty36_path='tfasty36'):
        """
        Initialize tfasty36 parser
        
        Args:
            tfasty36_path: Path to tfasty36 executable (default: 'tfasty36' in PATH)
        """
        self.tfasty36_path = tfasty36_path
    
    def run_tfasty36(self, protein_seq, dna_seq, protein_id='query', dna_id='target'):
        """
        Run tfasty36 alignment
        
        Args:
            protein_seq: Protein sequence (string)
            dna_seq: DNA sequence (string)
            protein_id: ID for protein (for FASTA header)
            dna_id: ID for DNA (for FASTA header)
            
        Returns:
            str: tfasty36 output, or None if failed
        """
        # Create temporary FASTA files
        import tempfile
        
        with tempfile.NamedTemporaryFile(mode='w', suffix='.fa', delete=False) as prot_file:
            prot_file.write(f'>{protein_id}\n{protein_seq}\n')
            prot_path = prot_file.name
        
        with tempfile.NamedTemporaryFile(mode='w', suffix='.fa', delete=False) as dna_file:
            dna_file.write(f'>{dna_id}\n{dna_seq}\n')
            dna_path = dna_file.name
        
        try:
            # Run tfasty36 - use EXACT same parameters as working pipeline
            cmd = [self.tfasty36_path, '-m', '10', prot_path, dna_path]  # Matrix format 10 (BLOSUM62)
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
            
            if result.returncode != 0:
                return None
            
            return result.stdout
        
        except Exception as e:
            print(f"Error running tfasty36: {e}")
            return None
        
        finally:
            # Clean up temporary files
            try:
                os.unlink(prot_path)
                os.unlink(dna_path)
            except:
                pass
    
    def parse_output(self, tfasty_output, protein_length):
        """
        Parse tfasty36 output using EXACT method from 4_borderline_pseudogene_pipeline.py
        
        Args:
            tfasty_output: Raw tfasty36 output string
            protein_length: Length of query protein (for coverage calculation)
            
        Returns:
            tuple: (identity_fraction, coverage_fraction, target_sequence, features_dict)
                   or None if parsing fails
        """
        if not tfasty_output:
            return None
        
        results = {}
        
        # Extract similarity scores from tfasty36 output
        score_match = re.search(r'sw_ident: ([\d.]+)', tfasty_output)
        if score_match:
            results['identity'] = float(score_match.group(1))
        
        sim_match = re.search(r'sw_sim: ([\d.]+)', tfasty_output)
        if sim_match:
            results['similarity'] = float(sim_match.group(1))
        
        bits_match = re.search(r'tfy_bits: ([\d.]+)', tfasty_output)
        if bits_match:
            results['bits_score'] = float(bits_match.group(1))
        
        expect_match = re.search(r'tfy_expect: ([\d.e+-]+)', tfasty_output)
        if expect_match:
            results['expect_value'] = expect_match.group(1)
        
        # Extract query (parent protein) sequence
        query_pattern = r'>.*?ENSP.*? \.\.\n;.*?\n;.*?\n;.*?\n;.*?\n;.*?\n;.*?\n;.*?\n(.*?)(?=\n>|$)'
        query_match = re.search(query_pattern, tfasty_output, re.DOTALL)
        if query_match:
            query_seq = query_match.group(1).strip()
            query_seq = re.sub(r'\s+', '', query_seq)
            query_seq = re.sub(r'[^A-Z-]', '', query_seq)  # Keep only letters and dashes
            results['query_sequence'] = query_seq
        
        # Extract target (p-gene) protein sequence
        # Look for the pseudogene sequence pattern
        target_pattern = r'>PG_.*? \.\.\n;.*?\n;.*?\n;.*?\n;.*?\n;.*?\n;.*?\n;.*?\n(.*?)(?=\n; al_cons:|$)'
        target_match = re.search(target_pattern, tfasty_output, re.DOTALL)
        if target_match:
            target_seq = target_match.group(1).strip()
            target_seq = re.sub(r'\s+', '', target_seq)
            target_seq = re.sub(r'[^A-Z-*Xx/\\]', '', target_seq)  # Keep letters, dashes, stop codons, frameshifts
            results['target_sequence'] = target_seq
        
        # Extract alignment consensus
        consensus_match = re.search(r'; al_cons:\n(.*?)(?=\n\n|$)', tfasty_output, re.DOTALL)
        if consensus_match:
            consensus = consensus_match.group(1).strip()
            results['alignment_consensus'] = consensus
        
        # Count alignment features (exactly like working script)
        if 'target_sequence' in results:
            target_seq = results['target_sequence']
            
            # PseudoPipe-style counting
            results['query_gaps'] = target_seq.count('-')  # NumInserts
            results['target_gaps'] = target_seq.count('-')  # NumDeletes  
            results['frameshifts'] = target_seq.count('/') + target_seq.count('\\')  # NumShifts
            results['stop_codons'] = target_seq.count('X') + target_seq.count('x') + target_seq.count('*')  # NumStops
            
            # Additional counts from consensus
            if 'alignment_consensus' in results:
                consensus = results['alignment_consensus']
                results['matches'] = consensus.count(':')  # Matching positions
                results['mismatches'] = consensus.count('.')  # Mismatched positions
                results['total_aligned'] = len(consensus.replace('\n', ''))
        
        # Calculate coverage
        if 'target_sequence' in results:
            # Remove gaps and stop codons for coverage calculation
            clean_target = results['target_sequence'].replace('-', '').replace('*', '').replace('X', '').replace('x', '').replace('/', '').replace('\\', '')
            results['coverage'] = min(1.0, len(clean_target) / protein_length)
        
        # Return identity (as fraction), coverage, target sequence, and all features
        if 'identity' in results and 'coverage' in results and 'target_sequence' in results:
            identity_fraction = results['identity']  # tfasty36 already reports as fraction (0.367 = 36.7%)
            return (identity_fraction, results['coverage'], results['target_sequence'], results)
        else:
            return None
    
    def parse_file(self, output_file):
        """
        Parse tfasty36 output file
        
        Args:
            output_file: Path to tfasty36 output file
            
        Returns:
            Parsed results (same as parse_output)
        """
        try:
            with open(output_file, 'r') as f:
                tfasty_output = f.read()
            
            # Note: protein_length needs to be provided separately
            # This method is for when you already have the output file
            return tfasty_output
        
        except FileNotFoundError:
            return None
        except Exception as e:
            print(f"Error reading file {output_file}: {e}")
            return None


def parse_tfasty36_simple(tfasty_output, protein_length):
    """
    Standalone function for parsing tfasty36 output
    
    Args:
        tfasty_output: Raw tfasty36 output string
        protein_length: Length of query protein
        
    Returns:
        tuple: (identity, coverage, protein_sequence) or None
    """
    parser = TfastyParser()
    result = parser.parse_output(tfasty_output, protein_length)
    
    if result:
        identity, coverage, protein_seq, features = result
        return (identity, coverage, protein_seq)
    else:
        return None


def main():
    """Example usage"""
    import sys
    
    if len(sys.argv) < 3:
        print("Usage: tfasty36_parser.py <protein_fasta> <dna_fasta>")
        print("Example: tfasty36_parser.py protein.fa dna.fa")
        sys.exit(1)
    
    # Read sequences
    from Bio import SeqIO
    
    protein_file = sys.argv[1]
    dna_file = sys.argv[2]
    
    protein_rec = next(SeqIO.parse(protein_file, 'fasta'))
    dna_rec = next(SeqIO.parse(dna_file, 'fasta'))
    
    # Run tfasty36
    parser = TfastyParser()
    output = parser.run_tfasty36(
        str(protein_rec.seq), str(dna_rec.seq),
        protein_rec.id, dna_rec.id
    )
    
    if output:
        result = parser.parse_output(output, len(protein_rec.seq))
        if result:
            identity, coverage, protein_seq, features = result
            print(f"Identity: {identity:.2%}")
            print(f"Coverage: {coverage:.2%}")
            print(f"Stop codons: {features.get('stop_codons', 0)}")
            print(f"Frameshifts: {features.get('frameshifts', 0)}")
            print(f"Protein sequence length: {len(protein_seq)}")
        else:
            print("Failed to parse output")
    else:
        print("Failed to run tfasty36")


if __name__ == '__main__':
    main()

