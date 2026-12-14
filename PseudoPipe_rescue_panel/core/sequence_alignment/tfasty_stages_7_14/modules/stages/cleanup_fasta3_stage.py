#!/usr/bin/env python3
"""
Stage 11c: Cleanup FASTA 3 - Reassign Exon Ranks
"""

import sys
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from modules.cleanup_fasta3 import FastaCleanup3
from base_stage import BaseStage, StageResult


class CleanupFasta3Stage(BaseStage):
    """Stage 11c: Reassign exon ranks and gene IDs"""
    
    def __init__(self, chr_id: str, strand: str, config):
        super().__init__(chr_id, strand, config)
        self.name = "CleanupFasta3Stage"
        
        # Input/output directories
        self.step3_dir = Path(config.output_dir) / 'pgenes' / strand / 'step_3'
        
        # Input files (from Stage 11b)
        self.input_gff = self.step3_dir / f"{chr_id}.fasta.clean.2.gff"
        self.input_fa = self.step3_dir / f"{chr_id}.fasta.clean.2.fa"
        
        # Output files
        self.output_gff = self.step3_dir / f"{chr_id}.fasta.clean.3.gff"
        self.output_fa = self.step3_dir / f"{chr_id}.fasta.clean.3.fa"
    
    def run(self) -> StageResult:
        """Execute Stage 11c"""
        print(f"\n{'='*80}")
        print(f"Stage 11c: Cleanup FASTA 3 - {self.chr_id} ({self.strand} strand)")
        print(f"{'='*80}")
        print(f"Input GFF:  {self.input_gff}")
        print(f"Input FA:   {self.input_fa}")
        print(f"Output GFF: {self.output_gff}")
        print(f"Output FA:  {self.output_fa}")
        print()
        
        # Check inputs
        if not self.input_gff.exists():
            raise FileNotFoundError(f"Input GFF not found: {self.input_gff}")
        if not self.input_fa.exists():
            raise FileNotFoundError(f"Input FASTA not found: {self.input_fa}")
        
        # Create output directory
        self.step3_dir.mkdir(parents=True, exist_ok=True)
        
        # Run cleanup
        cleaner = FastaCleanup3()
        num_kept = cleaner.process_file(
            str(self.input_gff),
            str(self.input_fa),
            str(self.output_gff),
            str(self.output_fa),
            self.chr_id
        )
        
        print(f"\n✓ Cleanup pass 3 complete!")
        print(f"  Fragments with reassigned exon ranks: {num_kept}")
        print(f"  Output GFF: {self.output_gff}")
        print(f"  Output FA:  {self.output_fa}")
        
        return StageResult(
            success=True,
            num_candidates=num_kept,
            message=f"Reassigned exon ranks for {num_kept} fragments"
        )


if __name__ == '__main__':
    # Test the stage
    from dataclasses import dataclass
    
    @dataclass
    class TestConfig:
        output_dir: str = "/gpfs/gibbs/pi/gerstein/xy264/af_pgene/output_pipeline/test_stages_chr21_plus"
    
    config = TestConfig()
    stage = CleanupFasta3Stage('21', 'plus', config)
    result = stage.run()
    print(f"\nResult: {result}")

