#!/usr/bin/env python3
"""
Stage 12: Check PolyA - Detect polyA tails
"""

import sys
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from modules.check_polya import PolyAChecker
from base_stage import BaseStage, StageResult


class CheckPolyaStage(BaseStage):
    """Stage 12: Check for polyA tails in downstream sequences"""
    
    def __init__(self, chr_id: str, strand: str, config):
        super().__init__(chr_id, strand, config)
        self.name = "CheckPolyaStage"
        
        # Input/output directories
        self.step3_dir = Path(config.output_dir) / 'pgenes' / strand / 'step_3'
        self.polya_dir = Path(config.output_dir) / 'pgenes' / strand / 'polya'
        
        # Input files (from Stage 11c)
        self.input_gff = self.step3_dir / f"{chr_id}.fasta.clean.3.gff"
        self.input_fa = self.step3_dir / f"{chr_id}.fasta.clean.3.fa"
        
        # Output files
        self.output_gff = self.polya_dir / f"{chr_id}.polya.1000.gff"
        self.output_fa = self.polya_dir / f"{chr_id}.polya.1000.fa"
    
    def run(self) -> StageResult:
        """Execute Stage 12"""
        print(f"\n{'='*80}")
        print(f"Stage 12: Check PolyA - {self.chr_id} ({self.strand} strand)")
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
        self.polya_dir.mkdir(parents=True, exist_ok=True)
        
        # Run polyA check
        checker = PolyAChecker()
        num_kept = checker.process_file(
            str(self.input_gff),
            str(self.input_fa),
            str(self.output_gff),
            str(self.output_fa),
            self.chr_id,
            Path(self.config.genome_dir)
        )
        
        print(f"\n✓ PolyA check complete!")
        print(f"  Fragments processed: {num_kept}")
        print(f"  Output GFF: {self.output_gff}")
        print(f"  Output FA:  {self.output_fa}")
        
        return StageResult(
            success=True,
            num_candidates=num_kept,
            message=f"Checked polyA for {num_kept} fragments"
        )


if __name__ == '__main__':
    # Test the stage
    from dataclasses import dataclass
    
    @dataclass
    class TestConfig:
        output_dir: str = "/gpfs/gibbs/pi/gerstein/xy264/af_pgene/output_pipeline/test_stages_chr21_plus"
        genome_dir: str = "/gpfs/gibbs/pi/gerstein/xy264/af_pgene/data/reference/Human"
    
    config = TestConfig()
    stage = CheckPolyaStage('21', 'plus', config)
    result = stage.run()
    print(f"\nResult: {result}")

