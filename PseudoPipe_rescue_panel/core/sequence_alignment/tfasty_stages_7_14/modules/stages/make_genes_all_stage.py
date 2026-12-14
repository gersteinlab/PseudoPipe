#!/usr/bin/env python3
"""
Stage 14: Make Genes (All) - Generate .all.gff and subset files with full classification
"""

import sys
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from modules.make_genes_all import GenesMaker
from base_stage import BaseStage, StageResult


class MakeGenesAllStage(BaseStage):
    """Stage 14: Create gene-level files with full PseudoPipe classification"""
    
    def __init__(self, chr_id: str, strand: str, config):
        super().__init__(chr_id, strand, config)
        self.name = "MakeGenesAllStage"
        
        # Input/output directories
        self.pexons_dir = Path(config.output_dir) / 'pgenes' / strand / 'pexons'
        self.pgenes_dir = Path(config.output_dir) / 'pgenes' / strand / 'pgenes'
        
        # Input files (from Stage 13)
        self.input_gff = self.pexons_dir / f"{chr_id}.pexon.gff"
        self.input_fa = self.pexons_dir / f"{chr_id}.pexon.fa"
        
        # Output files (multiple)
        self.output_gff = self.pgenes_dir / f"{chr_id}.sptrembl.all.gff"
        self.output_fa = self.pgenes_dir / f"{chr_id}.sptrembl.all.fa"
    
    def run(self) -> StageResult:
        """Execute Stage 14"""
        print(f"\n{'='*80}")
        print(f"Stage 14: Make Genes (All) - {self.chr_id} ({self.strand} strand)")
        print(f"{'='*80}")
        print(f"Input pexon GFF:  {self.input_gff}")
        print(f"Input pexon FA:   {self.input_fa}")
        print(f"Output directory: {self.pgenes_dir}")
        print()
        
        # Check inputs
        if not self.input_gff.exists():
            raise FileNotFoundError(f"Input pexon GFF not found: {self.input_gff}")
        if not self.input_fa.exists():
            raise FileNotFoundError(f"Input pexon FASTA not found: {self.input_fa}")
        
        # Create output directory
        self.pgenes_dir.mkdir(parents=True, exist_ok=True)
        
        # Run gene creation
        maker = GenesMaker()
        num_genes = maker.process_file(
            str(self.input_gff),
            str(self.input_fa),
            self.pgenes_dir,
            self.chr_id
        )
        
        print(f"\n✓ Gene creation complete!")
        print(f"  Genes created: {num_genes}")
        print(f"  Output files:")
        print(f"    - {self.chr_id}.sptrembl.all.gff/fa")
        print(f"    - {self.chr_id}.sptrembl.pssd1.gff/fa")
        print(f"    - {self.chr_id}.sptrembl.pssd2.gff/fa")
        print(f"    - {self.chr_id}.sptrembl.frag.gff/fa")
        print(f"    - {self.chr_id}.sptrembl.dup.gff/fa")
        print(f"    - {self.chr_id}.sptrembl.real.gff/fa")
        print(f"    - {self.chr_id}.parent.bounds.txt")
        
        return StageResult(
            success=True,
            num_candidates=num_genes,
            message=f"Created {num_genes} genes with full classification"
        )


if __name__ == '__main__':
    # Test the stage
    from dataclasses import dataclass
    
    @dataclass
    class TestConfig:
        output_dir: str = "/gpfs/gibbs/pi/gerstein/xy264/af_pgene/output_pipeline/test_stages_chr21_plus"
    
    config = TestConfig()
    stage = MakeGenesAllStage('21', 'plus', config)
    result = stage.run()
    print(f"\nResult: {result}")

