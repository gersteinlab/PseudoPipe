#!/usr/bin/env python3
"""
Make Genes (All) Module - Faithful implementation of PseudoPipe's makeGenes2.py

Merges exons into gene-level records WITH full classification.
Generates chr*.sptrembl.all.{gff,fa} and subset files.

Input: pexons/chr*.pexon.{gff,fa} (from Stage 13)
Output: pgenes/chr*.sptrembl.{all,pssd1,pssd2,frag,dup,real}.{gff,fa}
"""

import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple, Optional


class GenesMaker:
    """Create gene-level records from exon-level data (faithful to PseudoPipe)"""
    
    # Classification thresholds (from PseudoPipe)
    EXP_CUTOFF = 1e-10
    IDENT_CUTOFF = 0.40
    
    def __init__(self):
        """Initialize maker"""
        self.counter_hash = {}  # For PSSD short IDs
        self.special_hash = {}  # For protein annotations (RP, OR, Numt)
    
    def get_class(self, exp_cutoff: float, ident_cutoff: float,
                  num_of_exons: int, frac: float, expect: float, ident: float,
                  polya: str, disable: str, query: str,
                  query_start: int, query_end: int, query_len: int) -> Tuple[str, str]:
        """
        Classify pseudogene (faithful to PseudoPipe's getClass)
        
        Args:
            exp_cutoff: E-value cutoff (1e-10)
            ident_cutoff: Identity cutoff (0.40)
            num_of_exons: Number of exons
            frac: Query coverage fraction
            expect: E-value
            ident: Identity
            polya: PolyA type
            disable: Disable status ('0', 'd', 'D')
            query: Query protein ID
            query_start, query_end, query_len: Query coordinates
            
        Returns:
            (class_old, class_new) tuple
        """
        # FP if too low quality
        if expect > exp_cutoff or ident < ident_cutoff:
            return ('FP', 'FP')
        
        # Single exon classification
        if num_of_exons == 1:
            if frac > 0.95 and disable == '0' and ident > 0.95:
                kind = 'GENE-SINGLE'
            elif frac >= 0.7:
                kind = 'PSSD' + disable + polya
            else:
                kind = 'FRAG'
        # Multi-exon classification
        else:
            if (frac > 0.95 or (query_end - query_start + 1) >= (query_len - 10)) \
                    and disable == '0' and ident > 0.95:
                kind = 'GENE-MULT'
            else:
                kind = 'DUP'
        
        kind_new = kind
        
        # Get special annotations (if any)
        comment, comment2 = self.special_hash.get(query, ('', ''))
        
        # Refine classification
        if kind.startswith('PSSD') and disable == '0':
            kind_new = 'PSSD2'
        
        if kind.startswith('PSSD') and re.search(r'[dD]', disable):
            kind_new = 'PSSD1'
        
        if re.search(r'PSSD|GENE-SINGLE', kind) and comment == 'RP':
            kind_new = 'PSSD1'
        
        if kind.startswith('PSSD') and comment == 'OR':
            kind_new = 'OR'
        
        if kind.startswith('PSSD') and re.search('Numt', comment, re.I):
            kind_new = 'Numt'
        
        return (kind, kind_new)
    
    def process_file(self, input_gff: str, input_fa: str,
                     output_dir: Path, chr_name: str) -> int:
        """
        Process pexon GFF/FA and generate gene-level files
        
        Args:
            input_gff: Input GFF from Stage 13 (pexons/*.pexon.gff)
            input_fa: Input FASTA from Stage 13 (pexons/*.pexon.fa)
            output_dir: Output directory (pgenes/)
            chr_name: Chromosome name (e.g., '21')
            
        Returns:
            Number of genes created
        """
        print(f"Processing {input_gff}...")
        
        # Data structures
        exon_hash = {}  # match_id -> exon dict
        gene_ids = []  # ordered list of gene IDs
        gene_exon_hash = {}  # gene_id -> list of match_ids
        
        # Read pexon GFF (25 fields)
        with open(input_gff, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                
                fields = line.strip().split('\t')
                
                # Parse pexon.gff fields
                exon = {
                    'chr': fields[0],
                    'band': fields[3],
                    'chrom_start': int(fields[4]),
                    'chrom_end': int(fields[5]),
                    'strand': fields[6],
                    'query': fields[7],
                    'match_id': fields[8],
                    'gene_id': fields[9],
                    'exon_rank': int(fields[10]),
                    'num_of_exons': int(fields[11]),
                    'unique_name': fields[12],
                    'query_start': int(fields[13]),
                    'query_end': int(fields[14]),
                    'query_len': int(fields[15]),
                    'frac': float(fields[16]),
                    'num_inserts': int(fields[17]),
                    'num_deletes': int(fields[18]),
                    'num_shifts': int(fields[19]),
                    'num_stops': int(fields[20]),
                    'expect': fields[21],
                    'ident': float(fields[22]),
                    'polya': fields[23],
                    'disable': fields[24],
                    'query_seq': '',
                    'match_seq': ''
                }
                
                match_id = exon['match_id']
                gene_id = exon['gene_id']
                
                # Add to gene_exon_hash
                if gene_id not in gene_exon_hash:
                    gene_exon_hash[gene_id] = []
                gene_exon_hash[gene_id].append(match_id)
        
                # Track gene IDs (first exon = first occurrence)
                if exon['exon_rank'] == 1:
                    gene_ids.append(gene_id)
                
                exon_hash[match_id] = exon
        
        print(f"  Read {len(exon_hash)} exons, {len(gene_ids)} genes from GFF")
        
        # Read sequences from pexon FASTA
        with open(input_fa, 'r') as f:
            for line in f:
                if line.startswith('>'):
                    match_id = line.strip().split()[0][1:]
                    if match_id in exon_hash:
                        exon_hash[match_id]['query_seq'] = f.readline().strip()
                        exon_hash[match_id]['match_seq'] = f.readline().strip()
        
        # Create gene-level records
        gene_hash = {}
        g_to_true_gene_bounds = {}
        
        for gene_id in gene_ids:
            exon_array = gene_exon_hash[gene_id]
            
            if len(exon_array) == 1:
                # Single-exon gene
                gene = exon_hash[gene_id].copy()
                gene['num_of_exons'] = 1
                gene['exon_bound'] = f"({gene['chrom_start']}..{gene['chrom_end']})"
                gene['exon_len'] = str(gene['chrom_end'] - gene['chrom_start'] + 1)
                gene['intron_bound'] = '.'
                gene['intron_len'] = '.'
                
                g_to_true_gene_bounds[gene_id] = [
                    f"({gene['query_start']}..{gene['query_end']})",
                    str(gene['query_end'] - gene['query_start'] + 1)
                ]
                
                if gene['strand'] == '-':
                    gene['exon_bound'] = 'com' + gene['exon_bound']
                    g_to_true_gene_bounds[gene_id][0] = 'com' + g_to_true_gene_bounds[gene_id][0]
            
            else:
                # Multi-exon gene
                num_of_exons = len(exon_array)
                match_ids = exon_array
                
                first_exon = exon_hash[match_ids[0]]
                last_exon = exon_hash[match_ids[-1]]
                
                gene = {
                    'chr': first_exon['chr'],
                    'band': first_exon['band'],
                    'chrom_start': first_exon['chrom_start'],
                    'chrom_end': last_exon['chrom_end'],
                    'strand': first_exon['strand'],
                    'query': first_exon['query'],
                    'match_id': gene_id,
                    'gene_id': gene_id,
                    'unique_name': first_exon['unique_name'],
                    'query_len': first_exon['query_len'],
                    'num_of_exons': num_of_exons
                }
                
                # Query start/end and sorted match IDs
                if gene['strand'] == '-':
                    gene['query_start'] = last_exon['query_start']
                    gene['query_end'] = first_exon['query_end']
                    sorted_match_ids = match_ids[::-1]
                else:
                    gene['query_start'] = first_exon['query_start']
                    gene['query_end'] = last_exon['query_end']
                    sorted_match_ids = match_ids
                
                # Concatenate sequences
                gene['query_seq'] = '  '.join([exon_hash[mid]['query_seq'] for mid in sorted_match_ids])
                gene['match_seq'] = '  '.join([exon_hash[mid]['match_seq'] for mid in sorted_match_ids])
                
                # Aggregate metrics
                num_of_ins = sum(exon_hash[mid]['num_inserts'] for mid in match_ids)
                num_of_dels = sum(exon_hash[mid]['num_deletes'] for mid in match_ids)
                num_of_shifts = sum(exon_hash[mid]['num_shifts'] for mid in match_ids)
                num_of_stops = sum(exon_hash[mid]['num_stops'] for mid in match_ids)
                
                # Best E-value
                expect = min(float(exon_hash[mid]['expect']) for mid in match_ids)
                
                # Weighted average identity
                total_len = sum(len(exon_hash[mid]['match_seq']) for mid in match_ids)
                total_ident = sum(len(exon_hash[mid]['match_seq']) * exon_hash[mid]['ident'] for mid in match_ids)
                ident = total_ident / total_len if total_len > 0 else 0.0
                
                # Worst disable status
                disable = '0'
                for mid in match_ids:
                    exon_disable = exon_hash[mid]['disable']
                    if exon_disable == 'D':
                        disable = 'D'
                        break
                    elif exon_disable == 'd' and disable != 'D':
                        disable = 'd'
                
                gene['num_inserts'] = num_of_ins
                gene['num_deletes'] = num_of_dels
                gene['num_shifts'] = num_of_shifts
                gene['num_stops'] = num_of_stops
                gene['expect'] = f"{expect:.0e}" if expect >= 0.01 else f"{expect:.1e}"
                gene['ident'] = ident
                gene['disable'] = disable
                gene['frac'] = (gene['query_end'] - gene['query_start'] + 1) / gene['query_len']
                
                # PolyA from last exon (in sorted order)
                gene['polya'] = exon_hash[sorted_match_ids[-1]]['polya']
                
                # Build exon/intron bounds
                exon_bounds = []
                exon_lens = []
                t_exon_bounds = []
                t_exon_lens = []
                
                for mid in match_ids:
                    exon = exon_hash[mid]
                    exon_bounds.append(f"{exon['chrom_start']}..{exon['chrom_end']}")
                    exon_lens.append(str(exon['chrom_end'] - exon['chrom_start'] + 1))
                    t_exon_bounds.append(f"{exon['query_start']}..{exon['query_end']}")
                    t_exon_lens.append(str(exon['query_end'] - exon['query_start'] + 1))
                
                gene['exon_bound'] = '(' + ' '.join(exon_bounds) + ')'
                gene['exon_len'] = '(' + ' '.join(exon_lens) + ')'
                
                g_to_true_gene_bounds[gene_id] = [
                    '(' + ' '.join(t_exon_bounds) + ')',
                    '(' + ' '.join(t_exon_lens) + ')'
                ]
                
                # Calculate intron bounds
                coords = []
                for bound in exon_bounds:
                    start, end = bound.split('..')
                    coords.extend([int(start), int(end)])
                
                intron_bounds = []
                intron_lens = []
                for i in range(1, len(coords) - 1, 2):
                    intron_start = coords[i] + 1
                    intron_end = coords[i + 1] - 1
                    intron_bounds.append(f"{intron_start}..{intron_end}")
                    intron_lens.append(str(intron_end - intron_start + 1))
                
                if intron_bounds:
                    gene['intron_bound'] = '(' + ' '.join(intron_bounds) + ')'
                    gene['intron_len'] = '(' + ' '.join(intron_lens) + ')'
                else:
                    gene['intron_bound'] = '.'
                    gene['intron_len'] = '.'
                
                # Add "com" prefix for minus strand
                if gene['strand'] == '-':
                    gene['exon_bound'] = 'com' + gene['exon_bound']
                    gene['intron_bound'] = 'com' + gene['intron_bound']
                    gene['exon_len'] = 'com' + gene['exon_len']
                    gene['intron_len'] = 'com' + gene['intron_len']
                    g_to_true_gene_bounds[gene_id][0] = 'com' + g_to_true_gene_bounds[gene_id][0]
                    g_to_true_gene_bounds[gene_id][1] = 'com' + g_to_true_gene_bounds[gene_id][1]
            
            # Classify gene
            class_old, class_new = self.get_class(
                self.EXP_CUTOFF, self.IDENT_CUTOFF,
                gene['num_of_exons'], gene['frac'], float(gene['expect']), gene['ident'],
                gene['polya'], gene['disable'], gene['query'],
                gene['query_start'], gene['query_end'], gene['query_len']
            )
            
            gene['class_old'] = class_old
            gene['class_new'] = class_new
            gene['comment'] = self.special_hash.get(gene['query'], ('', ''))[0]
            gene['comment2'] = self.special_hash.get(gene['query'], ('', ''))[1]
            
            # Short ID for PSSD
            if class_new.startswith('PSSD'):
                q = gene['query']
                c = self.counter_hash.get(q, 1)
                gene['short_ID'] = f"{q}==={c}"
                self.counter_hash[q] = c + 1
            else:
                gene['short_ID'] = ''
            
            gene_hash[gene_id] = gene
        
        # Write output files
        self._write_output_files(gene_hash, gene_ids, g_to_true_gene_bounds, output_dir, chr_name)
        
        print(f"  Created {len(gene_ids)} genes")
        return len(gene_ids)
    
    def _write_output_files(self, gene_hash: Dict, gene_ids: List[str],
                           g_to_true_gene_bounds: Dict, output_dir: Path, chr_name: str):
        """Write all output GFF/FA files"""
        
        # Header
        header = '\t'.join([
            '#chr', 'pgene', 'pgene', 'band', 'chrom_start', 'chrom_end', 'strand', 'query', 'gene_id',
            'unique_name', 'query_start', 'query_end', 'query_len', 'frac', 'num_of_ins', 'num_of_dels',
            'num_of_shifts', 'num_of_stops', 'expect', 'ident', 'polya', 'disable', 'num_of_exons',
            'exon_bound', 'exon_len', 'intron_bound', 'intron_len', 'class_old', 'class_new', 'short_ID', 'comment', 'comment2'
        ]) + '\n'
        
        # Open all output files
        files = {}
        for suffix in ['all', 'pssd1', 'pssd2', 'frag', 'dup', 'real']:
            gff_path = output_dir / f"{chr_name}.sptrembl.{suffix}.gff"
            fa_path = output_dir / f"{chr_name}.sptrembl.{suffix}.fa"
            files[suffix] = {
                'gff': open(gff_path, 'w'),
                'fa': open(fa_path, 'w')
            }
            files[suffix]['gff'].write(header)
        
        # Write genes
        for gene_id in gene_ids:
            gene = gene_hash[gene_id]
            class_new = gene['class_new']
            
            # Write to .all files
            self._write_gene_record(files['all']['gff'], files['all']['fa'],
                                   gene_id, gene, g_to_true_gene_bounds)
        
            # Write to subset files
            if class_new == 'PSSD1':
                self._write_gene_record(files['pssd1']['gff'], files['pssd1']['fa'],
                                       gene_id, gene, None)
            elif class_new == 'PSSD2':
                self._write_gene_record(files['pssd2']['gff'], files['pssd2']['fa'],
                                       gene_id, gene, None)
            elif class_new == 'DUP':
                self._write_gene_record(files['dup']['gff'], files['dup']['fa'],
                                       gene_id, gene, None)
            elif class_new == 'FRAG':
                self._write_gene_record(files['frag']['gff'], files['frag']['fa'],
                                       gene_id, gene, None)
            elif class_new.startswith('GENE'):
                self._write_gene_record(files['real']['gff'], files['real']['fa'],
                                       gene_id, gene, None)
            # Skip FP, OR, Numt
        
        # Close all files
        for suffix in files:
            files[suffix]['gff'].close()
            files[suffix]['fa'].close()
        
        # Write parent bounds
        bounds_path = output_dir / f"{chr_name}.parent.bounds.txt"
        with open(bounds_path, 'w') as f:
            for gene_id in gene_ids:
                f.write(f"{gene_id} {g_to_true_gene_bounds[gene_id]}\n")
    
    def _write_gene_record(self, gff_file, fa_file, gene_id: str, gene: Dict,
                          g_to_true_gene_bounds: Optional[Dict]):
        """Write single gene record to GFF and FASTA"""
        
        # GFF line
        gff_file.write('\t'.join([
            gene['chr'], 'pgene', 'pgene', gene['band'],
            str(gene['chrom_start']), str(gene['chrom_end']), gene['strand'],
            gene['query'], gene_id, gene['unique_name'],
            str(gene['query_start']), str(gene['query_end']), str(gene['query_len']),
            f"{gene['frac']:.2f}",
            str(gene['num_inserts']), str(gene['num_deletes']),
            str(gene['num_shifts']), str(gene['num_stops']),
            gene['expect'], f"{gene['ident']:.2f}",
            gene['polya'], gene['disable'], str(gene['num_of_exons']),
            gene['exon_bound'], gene['exon_len'],
            gene['intron_bound'], gene['intron_len'],
            gene['class_old'], gene['class_new'],
            gene['short_ID'], gene['comment'], gene['comment2']
        ]) + '\n')
        
        # FASTA header
        gene_bounds = []
        if g_to_true_gene_bounds:
            gene_bounds = g_to_true_gene_bounds[gene_id]
        
        fa_file.write('  '.join([
            f">{gene_id}", gene['band'],
            str(gene['chrom_start']), str(gene['chrom_end']), gene['strand'],
            gene['query'],
            str(gene['query_start']), str(gene['query_end']), str(gene['query_len']),
            f"{gene['frac']:.2f}",
            str(gene['num_inserts']), str(gene['num_deletes']),
            str(gene['num_shifts']), str(gene['num_stops']),
            gene['expect'], f"{gene['ident']:.2f}",
            gene['polya'], gene['disable'], str(gene['num_of_exons']),
            gene['exon_bound'], gene['exon_len'],
            gene['intron_bound'], gene['intron_len'],
            gene['class_old'], gene['class_new'],
            gene['short_ID'], gene['comment'], gene['comment2']
        ] + gene_bounds) + '\n')
        
        fa_file.write(gene['query_seq'] + '\n')
        fa_file.write(gene['match_seq'] + '\n')


if __name__ == '__main__':
    if len(sys.argv) < 5:
        print("Usage: make_genes_all.py <pexon.gff> <pexon.fa> <output_dir> <chr>")
        sys.exit(1)
    
    maker = GenesMaker()
    num_genes = maker.process_file(sys.argv[1], sys.argv[2], Path(sys.argv[3]), sys.argv[4])
    print(f"\nGene creation complete: {num_genes} genes")
