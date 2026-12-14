#!/usr/bin/env python3
"""
Cleanup FASTA 3 Module - Adapted from PseudoPipe's cleanupFasta3.py

Reassigns exon ranks and gene IDs after overlap removal.

Input: step_3/chr*.fasta.clean.2.{gff,fa}
Output: step_3/chr*.fasta.clean.3.{gff,fa}
"""

import re
from pathlib import Path
from typing import Dict, Tuple


class FastaCleanup3:
    """Clean up FASTA alignments (third pass) - reassign exon ranks"""
    
    def __init__(self):
        """Initialize cleaner"""
        pass
    
    def process_file(self, input_gff: str, input_fa: str,
                     output_gff: str, output_fa: str, chr_name: str) -> int:
        """
        Process cleaned2 FASTA alignments (cleanup pass 3)
        
        Args:
            input_gff: Input GFF from Stage 11b
            input_fa: Input FASTA from Stage 11b
            output_gff: Output GFF path
            output_fa: Output FASTA path
            chr_name: Chromosome name (e.g., '21')
            
        Returns:
            Number of fragments kept
        """
        print(f"Processing {input_gff}...")
        
        # Read GFF and assign exon ranks
        gene_structure = {}  # GeneName -> num_exons
        gff_hash = {}        # UniqueName -> data
        sorted_names = []    # Ordered unique names
        
        with open(input_gff, 'r') as f:
            f.readline()  # Skip header
            
            for line in f:
                fields = line.strip().split('\t')
                
                # Parse fields from clean.2 GFF:
                # 0:chr, 1:clean2, 2:clean2, 3:chrom_start, 4:chrom_end, 5:strand,
                # 6:query, 7:gene_name, 8:unique_name, 9:query_start, 10:query_end,
                # 11:query_len, 12:expect, 13:score, 14:ident
                
                gene_name = fields[7]
                unique_name = fields[8]
                
                # Determine exon rank (count within gene)
                if gene_name in gene_structure:
                    gene_structure[gene_name] += 1
                else:
                    gene_structure[gene_name] = 1
                
                exon_rank = gene_structure[gene_name]
                
                # Store data with exon rank
                gff_hash[unique_name] = {
                    'chr': fields[0],
                    'chrom_start': fields[3],
                    'chrom_end': fields[4],
                    'strand': fields[5],
                    'query': fields[6],
                    'gene_name': gene_name,
                    'unique_name': unique_name,
                    'query_start': fields[9],
                    'query_end': fields[10],
                    'query_len': fields[11],
                    'expect': fields[12],
                    'score': fields[13],
                    'ident': fields[14],
                    'exon_rank': exon_rank
                }
                
                sorted_names.append(unique_name)
        
        # Load sequences from input FASTA
        fa_hash = self._load_fasta(input_fa)
        
        # Write output GFF
        with open(output_gff, 'w') as f:
            # Write header
            f.write('\t'.join([
                '#chr', 'clean3', 'clean3', 'chrom_start', 'chrom_end', 'strand',
                'query', 'match_id', 'gene_id', 'exon_rank', 'num_of_exons',
                'unique_name', 'query_start', 'query_end', 'query_len', 'expect',
                'ident'
            ]) + '\n')
            
            # Write data
            for unique_name in sorted_names:
                gff = gff_hash[unique_name]
                gene_name = gff['gene_name']
                num_of_exons = gene_structure[gene_name]
                exon_rank = gff['exon_rank']
                
                # Create match_id: chr===GeneName or chr===GeneName.N
                if num_of_exons > 1:
                    match_id = f"{chr_name}==={gene_name}.{exon_rank}"
                else:
                    match_id = f"{chr_name}==={gene_name}"
                
                # Create gene_id: chr===GeneName
                gene_id = f"{chr_name}==={gene_name}"
                
                # Write GFF line
                f.write('\t'.join([
                    gff['chr'], 'clean3', 'clean3',
                    gff['chrom_start'], gff['chrom_end'], gff['strand'],
                    gff['query'], match_id, gene_id,
                    str(exon_rank), str(num_of_exons), unique_name,
                    gff['query_start'], gff['query_end'], gff['query_len'],
                    gff['expect'], gff['ident']
                ]) + '\n')
        
        # Write output FASTA
        with open(output_fa, 'w') as f:
            for unique_name in sorted_names:
                if unique_name not in fa_hash:
                    print(f"  Warning: {unique_name} not found in FASTA")
                    continue
                
                gff = gff_hash[unique_name]
                gene_name = gff['gene_name']
                num_of_exons = gene_structure[gene_name]
                exon_rank = gff['exon_rank']
                query_seq, match_seq = fa_hash[unique_name]
                
                # Create match_id
                if num_of_exons > 1:
                    match_id = f"{chr_name}==={gene_name}.{exon_rank}"
                else:
                    match_id = f"{chr_name}==={gene_name}"
                
                # Write FASTA header
                f.write('  '.join([
                    f'>{match_id}',
                    gff['chrom_start'], gff['chrom_end'], gff['strand'],
                    gff['query'], str(exon_rank), str(num_of_exons),
                    f"{chr_name}==={unique_name}",
                    gff['query_start'], gff['query_end'], gff['query_len'],
                    gff['expect'], gff['ident']
                ]) + '\n')
                f.write(query_seq + '\n')
                f.write(match_seq + '\n')
        
        print(f"  Reassigned exon ranks for {len(sorted_names)} fragments")
        print(f"  Total genes: {len(gene_structure)}")
        return len(sorted_names)
    
    def _load_fasta(self, fasta_file: str) -> Dict[str, Tuple[str, str]]:
        """Load FASTA file into dict: {unique_name: (query_seq, match_seq)}"""
        fa_hash = {}
        name_tag_re = re.compile(r'^>(\S+)\s+')
        
        with open(fasta_file, 'r') as f:
            for line in f:
                mo = name_tag_re.match(line)
                if not mo:
                    continue
                
                # Extract unique_name from header
                # Header format: >unique_name  clean2  clean2  ...
                unique_name = mo.group(1)
                query_seq = f.readline().strip()
                match_seq = f.readline().strip()
                
                fa_hash[unique_name] = (query_seq, match_seq)
        
        return fa_hash


if __name__ == '__main__':
    import sys
    if len(sys.argv) < 6:
        print("Usage: cleanup_fasta3.py <input.gff> <input.fa> <output.gff> <output.fa> <chr>")
        sys.exit(1)
    
    cleaner = FastaCleanup3()
    num_kept = cleaner.process_file(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5])
    print(f"\nCleanup pass 3 complete: {num_kept} fragments kept")

