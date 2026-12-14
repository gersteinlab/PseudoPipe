#!/usr/bin/env python3
"""
Stage 13: Make Exons - Calculate disablement metrics for exon-level pseudogenes

Adapted from PseudoPipe's makeExons.py
"""

import sys
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from modules.make_exons import ExonMaker
from base_stage import BaseStage, StageResult


class MakeExonsStage(BaseStage):
    """Stage 13: Create pexon files with disablement metrics"""
    
    def __init__(self, chr_id: str, strand: str, config):
        super().__init__(chr_id, strand, config)
        self.name = "MakeExonsStage"
        
        # Input directories
        self.polya_dir = Path(config.output_dir) / 'pgenes' / strand / 'polya'
        self.step3_dir = Path(config.output_dir) / 'pgenes' / strand / 'step_3'
        
        # Output directory
        self.pexons_dir = Path(config.output_dir) / 'pgenes' / strand / 'pexons'
        self.pexons_dir.mkdir(parents=True, exist_ok=True)
        
        # Input files (from Stage 12 and Stage 11c)
        self.input_polya_gff = self.polya_dir / f"{chr_id}.polya.1000.gff"
        self.input_clean3_fa = self.step3_dir / f"{chr_id}.fasta.clean.3.fa"
        
        # Output files
        self.output_gff = self.pexons_dir / f"{chr_id}.pexon.gff"
        self.output_fa = self.pexons_dir / f"{chr_id}.pexon.fa"
    
    def run(self) -> StageResult:
        """Execute Stage 13"""
        print(f"\n{'='*80}")
        print(f"Stage 13: Make Exons - {self.chr_id} ({self.strand} strand)")
        print(f"{'='*80}")
        print(f"Input polya GFF:  {self.input_polya_gff}")
        print(f"Input clean3 FA:  {self.input_clean3_fa}")
        print(f"Output pexon GFF: {self.output_gff}")
        print(f"Output pexon FA:  {self.output_fa}")
        print()
        
        # Check inputs
        if not self.input_polya_gff.exists():
            raise FileNotFoundError(f"Input polya GFF not found: {self.input_polya_gff}")
        if not self.input_clean3_fa.exists():
            raise FileNotFoundError(f"Input clean3 FASTA not found: {self.input_clean3_fa}")
        
        # Run exon creation
        maker = ExonMaker()
        num_exons = maker.process_file(
            str(self.input_polya_gff),
            str(self.input_clean3_fa),
            str(self.output_gff),
            str(self.output_fa),
            self.chr_id
        )
        
        print(f"\n✓ Exon creation complete!")
        print(f"  Exons created: {num_exons}")
        print(f"  Output GFF: {self.output_gff}")
        print(f"  Output FA:  {self.output_fa}")
        
        return StageResult(
            success=True,
            num_candidates=num_exons,
            message=f"Created {num_exons} pexon records"
        )


if __name__ == '__main__':
    # Test the stage
    from dataclasses import dataclass
    
    @dataclass
    class TestConfig:
        output_dir: str = "/gpfs/gibbs/pi/gerstein/xy264/af_pgene/output_pipeline/test_stages_chr21_plus"
    
    config = TestConfig()
    stage = MakeExonsStage('21', 'plus', config)
    result = stage.run()
    print(f"\nResult: {result}")

