#!/usr/bin/env python3
"""
Stage 3: Remove Overlap Same Query - Remove overlapping BLAST hits from same parent protein

Adapted from PseudoPipe's removeOverlapSameQuery.py
When two hits overlap and come from the same query protein, only the better hit is kept.
When two hits overlap but come from different queries, both may be kept based on E-value criteria.

Input: <output_dir>/pgenes/[plus|minus]/gff/ensembl-gene-masked/chr*.ensembl.masked.gff
Output: <output_dir>/pgenes/[plus|minus]/gff/remove-overlap-same-query/chr*.same.query.removed.gff
"""

import os
import sys
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from base_stage import BaseStage, StageResult
from modules.overlap_removal import OverlapRemover


class RemoveOverlapSameQueryStage(BaseStage):
    """
    Stage 3: Remove overlapping BLAST hits from same query protein
    
    Uses the existing OverlapRemover module to filter overlapping hits.
    """
    
    def __init__(self, chr_id, strand, config):
        super().__init__(chr_id, strand, config)
        
        # Input: Ensembl-masked GFF files
        self.input_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'ensembl-gene-masked'
        self.input_file = self.input_dir / f"{self.chr_id}.ensembl.masked.gff"
        
        # Output: Overlap-removed GFF files
        self.output_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'remove-overlap-same-query'
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.output_file = self.output_dir / f"{self.chr_id}.same.query.removed.gff"
        
        # Initialize OverlapRemover
        skip_filtering = getattr(self.config, 'skip_blast_score_filtering', False)
        self.overlap_remover = OverlapRemover(
            evalue_cutoff=1e-3,  # PseudoPipe default
            overlap_threshold=30,  # PseudoPipe default
            skip_score_filtering=skip_filtering
        )
    
    def run(self):
        """Execute overlap removal"""
        print(f"\n{'='*80}")
        print(f"Stage 3: Remove Overlap Same Query - chr{self.chr_id} ({self.strand} strand)")
        print(f"{'='*80}")
        
        # Check input file exists
        if not self.input_file.exists():
            print(f"ERROR: Input file not found: {self.input_file}")
            return StageResult(success=False, message="Input file not found")
        
        # Process file using existing OverlapRemover
        print(f"Processing: {self.input_file}")
        print(f"Removing overlapping hits from same query...")
        
        self.overlap_remover.process_file(
            str(self.input_file),
            str(self.output_file)
        )
        
        # Count output lines
        with open(self.output_file, 'r') as f:
            output_count = sum(1 for line in f if not line.startswith('#'))
        
        # Count input lines for comparison
        with open(self.input_file, 'r') as f:
            input_count = sum(1 for line in f if not line.startswith('#'))
        
        print(f"\n✓ Overlap removal complete")
        print(f"  Input hits: {input_count}")
        print(f"  Output hits: {output_count}")
        print(f"  Removed: {input_count - output_count}")
        print(f"  Output: {self.output_file}")
        
        return StageResult(
            success=True,
            message="Overlap removal complete",
            num_candidates=output_count,
            output_files=[str(self.output_file)]
        )
    
    def get_output_file(self):
        """Return path to output file"""
        return self.output_file


if __name__ == '__main__':
    print("RemoveOverlapSameQueryStage module loaded successfully")

