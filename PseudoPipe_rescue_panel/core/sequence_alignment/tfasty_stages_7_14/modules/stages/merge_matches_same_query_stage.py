#!/usr/bin/env python3
"""
Stage 4: Merge Matches Same Query - Merge adjacent BLAST hits into multi-exon pseudogenes

Adapted from PseudoPipe's mergeMatchesSameQuery.py
For matches from the same query, merges adjacent matches into genes and creates collapsed representation.

Input: <output_dir>/pgenes/[plus|minus]/gff/remove-overlap-same-query/chr*.same.query.removed.gff
Output: <output_dir>/pgenes/[plus|minus]/gff/merged-same-query/chr*.merged.gff
        <output_dir>/pgenes/[plus|minus]/gff/merged-same-query/chr*.collapsed.gff
"""

import os
import sys
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from base_stage import BaseStage, StageResult
from modules.hit_merging import HitMerger


class MergeMatchesSameQueryStage(BaseStage):
    """
    Stage 4: Merge adjacent BLAST hits from same query into multi-exon genes
    
    Uses the existing HitMerger module to merge adjacent hits.
    """
    
    def __init__(self, chr_id, strand, config):
        super().__init__(chr_id, strand, config)
        
        # Input: Overlap-removed GFF files
        self.input_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'remove-overlap-same-query'
        self.input_file = self.input_dir / f"{self.chr_id}.same.query.removed.gff"
        
        # Output: Merged GFF files
        self.output_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'merged-same-query'
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.output_merged = self.output_dir / f"{self.chr_id}.merged.gff"
        self.output_collapsed = self.output_dir / f"{self.chr_id}.collapsed.gff"
        
        # Initialize HitMerger
        self.hit_merger = HitMerger(
            query_gap_cutoff=60,       # PseudoPipe default
            chrom_distance_cutoff=100000  # PseudoPipe default
        )
    
    def run(self):
        """Execute hit merging"""
        print(f"\n{'='*80}")
        print(f"Stage 4: Merge Matches Same Query - chr{self.chr_id} ({self.strand} strand)")
        print(f"{'='*80}")
        
        # Check input file exists
        if not self.input_file.exists():
            print(f"ERROR: Input file not found: {self.input_file}")
            return StageResult(success=False, message="Input file not found")
        
        # Process file using existing HitMerger
        print(f"Processing: {self.input_file}")
        print(f"Merging adjacent hits from same query...")
        
        self.hit_merger.process_file(
            str(self.input_file),
            str(self.output_merged),
            str(self.output_collapsed),
            self.chr_id
        )
        
        # Count output lines
        with open(self.output_merged, 'r') as f:
            merged_count = sum(1 for line in f if not line.startswith('#'))
        
        with open(self.output_collapsed, 'r') as f:
            collapsed_count = sum(1 for line in f if not line.startswith('#'))
        
        # Count input lines for comparison
        with open(self.input_file, 'r') as f:
            input_count = sum(1 for line in f if not line.startswith('#'))
        
        print(f"\n✓ Hit merging complete")
        print(f"  Input hits: {input_count}")
        print(f"  Merged hits (detailed): {merged_count}")
        print(f"  Collapsed genes: {collapsed_count}")
        print(f"  Output merged: {self.output_merged}")
        print(f"  Output collapsed: {self.output_collapsed}")
        
        return StageResult(
            success=True,
            message="Hit merging complete",
            num_candidates=collapsed_count,
            output_files=[str(self.output_merged), str(self.output_collapsed)]
        )
    
    def get_output_file(self):
        """Return path to primary output file (collapsed)"""
        return self.output_collapsed


if __name__ == '__main__':
    print("MergeMatchesSameQueryStage module loaded successfully")

