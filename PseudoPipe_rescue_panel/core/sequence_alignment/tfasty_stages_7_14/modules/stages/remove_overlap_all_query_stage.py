#!/usr/bin/env python3
"""
Stage 5: Remove Overlap All Query - Remove overlaps between different query proteins

Adapted from PseudoPipe's removeOverlapAllQuery.py
When genes from different queries overlap, keeps the one with better E-value/score.

Input: <output_dir>/pgenes/[plus|minus]/gff/merged-same-query/chr*.collapsed.gff
Output: <output_dir>/pgenes/[plus|minus]/gff/remove-overlap-all-query/chr*.all.query.removed.gff
"""

import os
import sys
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from base_stage import BaseStage, StageResult
from modules.overlap_removal_all import OverlapRemoverAll


class RemoveOverlapAllQueryStage(BaseStage):
    """
    Stage 5: Remove overlaps between genes from different query proteins
    """
    
    def __init__(self, chr_id, strand, config):
        super().__init__(chr_id, strand, config)
        
        # Input: Merged GFF files (both collapsed and exon-level)
        self.input_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'merged-same-query'
        self.input_collapsed = self.input_dir / f"{self.chr_id}.collapsed.gff"
        self.input_exons = self.input_dir / f"{self.chr_id}.merged.gff"
        
        # Output: Overlap-removed GFF files (exon-level, all queries)
        self.output_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'remove-overlap-all-query'
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.output_file = self.output_dir / f"{self.chr_id}.all.query.removed.gff"
        
        # Initialize OverlapRemoverAll
        self.overlap_remover = OverlapRemoverAll()
    
    def run(self) -> StageResult:
        """Execute overlap removal for all queries"""
        print(f"\n{'='*80}")
        print(f"Stage 5: Remove Overlap All Query - chr{self.chr_id} ({self.strand} strand)")
        print(f"{'='*80}")
        
        # Check input files
        if not self.input_collapsed.exists():
            self.logger.warning(f"Input collapsed file not found: {self.input_collapsed}")
            self.output_file.touch()
            return StageResult(success=True, message="Input missing", num_candidates=0, output_files=[])
        
        if not self.input_exons.exists():
            self.logger.warning(f"Input exons file not found: {self.input_exons}")
            self.output_file.touch()
            return StageResult(success=True, message="Input missing", num_candidates=0, output_files=[])
        
        print(f"Input (collapsed): {self.input_collapsed}")
        print(f"Input (exons):     {self.input_exons}")
        print(f"Output:            {self.output_file}")
        
        # Process files (Step 1: collapsed → kept genes, Step 2: exons → output)
        try:
            num_input, num_output = self.overlap_remover.process_file(
                str(self.input_collapsed),
                str(self.input_exons),
                str(self.output_file)
            )
            
            print(f"\n✓ Overlap removal (all queries) complete")
            print(f"  Input genes: {num_input}")
            print(f"  Output exons: {num_output} (exon-level records)")
            
            # Sort output by chrom_start (column 4, 1-indexed)
            # PseudoPipe: sort -g -k 4 file.gff > file.gff.sorted.by.start
            sorted_file = Path(str(self.output_file) + '.sorted.by.start')
            sort_cmd = f'sort -g -k 4 {self.output_file} > {sorted_file}'
            print(f"\n✓ Sorting output...")
            result = os.system(sort_cmd)
            if result != 0:
                raise RuntimeError(f"Sort command failed (exit code: {result})")
            
            print(f"  Created: {sorted_file}")
            
            return StageResult(
                success=True,
                message="Overlap removal complete",
                num_candidates=num_output,
                output_files=[str(self.output_file), str(sorted_file)]
            )
        
        except Exception as e:
            self.logger.error(f"Error processing file: {e}")
            import traceback
            traceback.print_exc()
            return StageResult(
                success=False,
                message=f"Error: {e}",
                num_candidates=0,
                output_files=[]
            )


if __name__ == '__main__':
    print("RemoveOverlapAllQueryStage module loaded successfully")

