#!/usr/bin/env python3
"""
Stage 2: Filter Ensembl Gene - Remove BLAST hits overlapping with known exons

Adapted from PseudoPipe's filterEnsemblGene.py
Masks or excludes BLAST hits that significantly overlap (>=30bp) with known Ensembl exons
to avoid calling active coding genes as pseudogenes.

Input: <output_dir>/blast/processed/chr*_[P|M]_blastHits.sorted
Output: <output_dir>/pgenes/[plus|minus]/gff/ensembl-gene-masked/chr*.ensembl.masked.gff
"""

import os
import sys
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from base_stage import BaseStage, StageResult


class FilterEnsemblGeneStage(BaseStage):
    """
    Stage 2: Filter BLAST hits that overlap with known gene exons
    
    Uses Ensembl/GENCODE GTF to identify protein-coding exons and filters
    BLAST hits that significantly overlap (>=30bp) with them.
    """
    
    OVERLAP_THRESHOLD = 30  # Minimum overlap (bp) to filter (from PseudoPipe)
    
    def __init__(self, chr_id, strand, config):
        super().__init__(chr_id, strand, config)
        
        # Input: BLAST processed files (SORTED - matches PseudoPipe)
        self.blast_dir = Path(self.config.output_dir) / 'blast' / 'processed'
        strand_suffix = 'P' if self.strand == 'plus' else 'M'
        self.input_file = self.blast_dir / f"{self.chr_id}_{strand_suffix}_blastHits.sorted"
        
        # Output: Ensembl-gene-masked GFF files
        self.output_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'ensembl-gene-masked'
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.output_file = self.output_dir / f"{self.chr_id}.ensembl.masked.gff"
    
    def _load_exon_masks(self):
        """
        Load exon coordinates from GTF file for this chromosome
        
        Returns:
            tuple: (mask_starts, mask_ends) - sorted lists of exon coordinates
        """
        gtf_file = self.config.ensembl_gtf if hasattr(self.config, 'ensembl_gtf') and self.config.ensembl_gtf else self.config.gencode_gtf
        
        print(f"Loading exon masks from: {gtf_file}")
        
        # Initialize with sentinel values at boundaries
        mask_starts = [0, 1000000000000]
        mask_ends = [0, 1000000000000]
        
        # Map chromosome name (GTF uses "chr21", we use "21")
        chr_name = f"chr{self.chr_id}"
        strand_symbol = '+' if self.strand == 'plus' else '-'
        
        exon_count = 0
        with open(gtf_file, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                
                fields = line.strip().split('\t')
                if len(fields) < 9:
                    continue

                chrom, feature, start, end, strand = fields[0], fields[2], fields[3], fields[4], fields[6]

                # Filter for this chromosome, strand, and exons only
                if chrom != chr_name or strand != strand_symbol or feature != 'exon':
                    continue

                # Mask ONLY protein-coding gene exons. Modern GENCODE/Ensembl GTFs annotate
                # pseudogenes (including the ancient pseudogenes this pipeline is calling) with
                # their own *_pseudogene biotypes. Masking every exon biotype therefore deletes
                # the very loci we want. PseudoPipe v1 masked only functional coding exons, so we
                # restrict the mask the same way. Handles both GENCODE (gene_type) and Ensembl
                # (gene_biotype) attribute keys.
                attrs = fields[8]
                if 'gene_type "protein_coding"' not in attrs and 'gene_biotype "protein_coding"' not in attrs:
                    continue

                start_pos = int(start)
                end_pos = int(end)
                
                # Insert before the last sentinel value
                mask_starts.insert(-1, start_pos)
                mask_ends.insert(-1, end_pos)
                exon_count += 1
        
        print(f"  Loaded {exon_count} exons for chr{self.chr_id} ({self.strand} strand)")
        
        return mask_starts, mask_ends
    
    def _locate_match(self, chr_start, chr_end, index, mask_starts, mask_ends):
        """
        Find indices of exons at or immediately to the left of match positions
        
        Args:
            chr_start: Match start position
            chr_end: Match end position
            index: Starting search index (exploits sorted order)
            mask_starts: List of exon start positions
            mask_ends: List of exon end positions
            
        Returns:
            tuple: (start_idx, starts_between, end_idx, ends_between, new_index)
        """
        # Find first mask starting beyond chr_start, then back up
        while mask_starts[index] <= chr_start:
            index += 1
        index -= 1
        start_idx = index
        starts_between = (chr_start > mask_ends[index])
        
        # Find first mask starting beyond chr_end, then back up
        while mask_starts[index] <= chr_end:
            index += 1
        index -= 1
        end_idx = index
        ends_between = (chr_end > mask_ends[index])
        
        return start_idx, starts_between, end_idx, ends_between, start_idx
    
    def run(self):
        """Execute Ensembl gene filtering"""
        print(f"\n{'='*80}")
        print(f"Stage 2: Filter Ensembl Gene - chr{self.chr_id} ({self.strand} strand)")
        print(f"{'='*80}")
        
        # Check input file exists
        if not self.input_file.exists():
            print(f"ERROR: Input file not found: {self.input_file}")
            return StageResult(success=False, message="Input file not found")
        
        # Load exon masks
        mask_starts, mask_ends = self._load_exon_masks()
        
        # Process BLAST hits and filter
        print(f"Filtering BLAST hits...")
        
        kept_count = 0
        filtered_count = 0
        
        with open(self.input_file, 'r') as infile, open(self.output_file, 'w') as outfile:
            # Copy header
            header = infile.readline()
            outfile.write(header)
            
            # Parse header to get column indices
            col_names = header.strip().split('\t')
            chr_start_col = col_names.index('chr_start')
            chr_end_col = col_names.index('chr_end')
            
            # Process each hit
            index = 0  # Track position in mask arrays
            for line in infile:
                fields = line.strip().split('\t')
                chr_start = int(fields[chr_start_col])
                chr_end = int(fields[chr_end_col])
                
                # Locate match relative to exon masks
                start_idx, starts_between, end_idx, ends_between, index = self._locate_match(
                    chr_start, chr_end, index, mask_starts, mask_ends
                )
                
                # Determine if hit should be kept (following PseudoPipe logic)
                keep = False
                
                if starts_between:
                    # Hit starts between two exons
                    if ends_between and start_idx == end_idx:
                        # Contained in one non-coding region (no overlap)
                        keep = True
                    elif not ends_between and (start_idx + 1) == end_idx:
                        # Ends in right exon, check overlap
                        overlap = chr_end - mask_starts[end_idx] + 1
                        if overlap < self.OVERLAP_THRESHOLD:
                            keep = True
                else:
                    # Hit starts in an exon
                    if ends_between and start_idx == end_idx:
                        # Ends between exons, check overlap
                        overlap = mask_ends[end_idx] - chr_start + 1
                        if overlap < self.OVERLAP_THRESHOLD:
                            keep = True
                
                if keep:
                    outfile.write(line)
                    kept_count += 1
                else:
                    filtered_count += 1
        
        print(f"\n✓ Ensembl gene filtering complete")
        print(f"  Input hits: {kept_count + filtered_count}")
        print(f"  Kept: {kept_count}")
        print(f"  Filtered (overlap with exons): {filtered_count}")
        print(f"  Output: {self.output_file}")
        
        return StageResult(
            success=True,
            message="Ensembl gene filtering complete",
            num_candidates=kept_count,
            output_files=[str(self.output_file)]
        )
    
    def get_output_file(self):
        """Return path to output file"""
        return self.output_file


if __name__ == '__main__':
    print("FilterEnsemblGeneStage module loaded successfully")

