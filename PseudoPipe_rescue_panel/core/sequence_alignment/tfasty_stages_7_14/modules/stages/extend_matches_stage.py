#!/usr/bin/env python3
"""
Stage 6: Extend Matches - Extend match regions and extract genomic sequences

Adapted from PseudoPipe's extendMatches.py
Extends matches to cover full query protein length + buffer, extracts sequences.

Input: <output_dir>/pgenes/[plus|minus]/gff/remove-overlap-all-query/chr*.all.query.removed.gff
Output: <output_dir>/pgenes/[plus|minus]/gff/extended/chr*.extended.gff
        <output_dir>/pgenes/[plus|minus]/gff/extended/chr*.extended.fa
"""

import os
import sys
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from base_stage import BaseStage, StageResult
from modules.extend_matches import MatchExtender


class ExtendMatchesStage(BaseStage):
    """
    Stage 6: Extend matches and extract genomic sequences
    
    Creates BOTH .gff and .fa files
    """
    
    def __init__(self, chr_id, strand, config):
        super().__init__(chr_id, strand, config)
        
        # Input: Overlap-removed GFF files (all queries) - SORTED version
        self.input_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'remove-overlap-all-query'
        self.input_file = self.input_dir / f"{self.chr_id}.all.query.removed.gff.sorted.by.start"
        
        # Output: Extended GFF + FASTA files
        self.output_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'extended'
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.output_gff = self.output_dir / f"{self.chr_id}.extended.gff"
        self.output_fa = self.output_dir / f"{self.chr_id}.extended.fa"
        
        # Initialize MatchExtender
        self.match_extender = MatchExtender(
            genome_dir=self.config.genome_dir,
            extension_buffer=60  # PseudoPipe default: 60bp (~20aa)
        )
    
    def run(self) -> StageResult:
        """Execute match extension and sequence extraction"""
        print(f"\n{'='*80}")
        print(f"Stage 6: Extend Matches - chr{self.chr_id} ({self.strand} strand)")
        print(f"{'='*80}")
        
        # Check input file
        if not self.input_file.exists():
            self.logger.warning(f"Input file not found: {self.input_file}")
            # Create empty outputs
            self.output_gff.touch()
            self.output_fa.touch()
            return StageResult(
                success=True,
                message="Input file missing",
                num_candidates=0,
                output_files=[str(self.output_gff), str(self.output_fa)]
            )
        
        print(f"Input:  {self.input_file}")
        print(f"Output GFF: {self.output_gff}")
        print(f"Output FA:  {self.output_fa}")
        
        # Process file
        try:
            num_extended = self.match_extender.process_file(
                str(self.input_file),
                str(self.output_gff),
                str(self.output_fa),
                self.chr_id
            )
            
            print(f"\n✓ Match extension complete")
            print(f"  Extended matches: {num_extended}")
            print(f"  GFF file: {self.output_gff}")
            print(f"  FASTA file: {self.output_fa}")
            
            return StageResult(
                success=True,
                message="Match extension complete",
                num_candidates=num_extended,
                output_files=[str(self.output_gff), str(self.output_fa)]
            )
        
        except Exception as e:
            self.logger.error(f"Error extending matches: {e}")
            import traceback
            traceback.print_exc()
            return StageResult(
                success=False,
                message=f"Error: {e}",
                num_candidates=0,
                output_files=[]
            )


if __name__ == '__main__':
    print("ExtendMatchesStage module loaded successfully")

