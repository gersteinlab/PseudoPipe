#!/usr/bin/env python3
"""
Stage 11b: Cleanup FASTA 2

Removes overlapping fragments by selecting best based on E-value and score.

Input: pgenes/[plus|minus]/step_3/chr*.fasta.clean.1.{gff,fa}
Output: pgenes/[plus|minus]/step_3/chr*.fasta.clean.2.{gff,fa}
"""

import sys
from pathlib import Path

# Add parent directories to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))
sys.path.insert(0, str(Path(__file__).parent.parent))

from base_stage import BaseStage, StageResult
from cleanup_fasta2 import FastaCleanup2


class CleanupFasta2Stage(BaseStage):
    """
    Stage 11b: Cleanup FASTA 2
    """
    
    def __init__(self, chr_id: str, strand: str, config):
        super().__init__(chr_id, strand, config)
        
        # Input/output paths
        self.input_dir = self.get_output_dir('step_3')
        self.output_dir = self.input_dir  # Same directory
        
        self.input_gff = self.input_dir / f"{self.chr_id}.fasta.clean.1.gff"
        self.input_fa = self.input_dir / f"{self.chr_id}.fasta.clean.1.fa"
        self.output_gff = self.output_dir / f"{self.chr_id}.fasta.clean.2.gff"
        self.output_fa = self.output_dir / f"{self.chr_id}.fasta.clean.2.fa"
        
        # Initialize cleaner
        self.cleaner = FastaCleanup2(expect_cutoff=1e-6, overlap_threshold=30)
    
    def run(self) -> StageResult:
        """Execute cleanup pass 2"""
        print(f"\n{'='*80}")
        print(f"Stage 11b: Cleanup FASTA 2 - {self.chr_id} ({self.strand} strand)")
        print(f"{'='*80}")
        
        # Check inputs
        if not self.input_gff.exists():
            self.logger.error(f"Input GFF not found: {self.input_gff}")
            return StageResult(success=False, message="Input GFF missing", num_candidates=0)
        
        if not self.input_fa.exists():
            self.logger.error(f"Input FASTA not found: {self.input_fa}")
            return StageResult(success=False, message="Input FASTA missing", num_candidates=0)
        
        print(f"Input GFF:  {self.input_gff}")
        print(f"Input FA:   {self.input_fa}")
        print(f"Output GFF: {self.output_gff}")
        print(f"Output FA:  {self.output_fa}")
        print()
        
        try:
            # Run cleanup
            num_kept = self.cleaner.process_file(
                str(self.input_gff),
                str(self.input_fa),
                str(self.output_gff),
                str(self.output_fa)
            )
            
            print(f"\n✓ Cleanup pass 2 complete!")
            print(f"  Non-overlapping fragments: {num_kept}")
            print(f"  Output GFF: {self.output_gff}")
            print(f"  Output FA:  {self.output_fa}")
            
            return StageResult(
                success=True,
                message=f"Kept {num_kept} non-overlapping fragments",
                num_candidates=num_kept,
                output_files=[str(self.output_gff), str(self.output_fa)]
            )
        
        except Exception as e:
            self.logger.error(f"Error in cleanup pass 2: {e}", exc_info=True)
            return StageResult(success=False, message=str(e), num_candidates=0)


if __name__ == '__main__':
    print("CleanupFasta2Stage loaded successfully")

