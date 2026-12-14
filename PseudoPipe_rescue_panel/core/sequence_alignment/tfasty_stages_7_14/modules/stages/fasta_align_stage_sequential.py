#!/usr/bin/env python3
"""
Stage 7-9: FASTA Alignment - Run tfasty36 alignment

Adapted from PseudoPipe's fastaAlign.py
Aligns extended genomic sequences against parent proteins using tfasty36.

Input: <output_dir>/pgenes/[plus|minus]/gff/extended/chr*.extended.{gff,fa}
Output: <output_dir>/pgenes/[plus|minus]/fastaOut/chr*.fasta.align.log
        <output_dir>/pgenes/[plus|minus]/fastaOut/chr*_fx2seqId.p
"""

import os
import sys
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from base_stage import BaseStage, StageResult
from modules.fasta_align import FastaAligner


class FastaAlignStage(BaseStage):
    """
    Stage 7-9: Run FASTA alignment (tfasty36)
    """
    
    def __init__(self, chr_id, strand, config):
        super().__init__(chr_id, strand, config)
        
        # Input: Extended GFF + FASTA files
        self.input_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'extended'
        self.input_gff = self.input_dir / f"{self.chr_id}.extended.gff"
        self.input_fa = self.input_dir / f"{self.chr_id}.extended.fa"
        
        # Output: FASTA alignment logs
        self.output_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'fastaOut'
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.output_log = self.output_dir / f"{self.chr_id}.fasta.align.log"
        self.output_pickle = self.output_dir / f"{self.chr_id}_fx2seqId.p"
        
        # Initialize FastaAligner
        tfasty36_path = getattr(self.config, 'tfasty36_path', 'tfasty36')
        self.aligner = FastaAligner(tfasty36_path=tfasty36_path)
    
    def run(self) -> StageResult:
        """Execute FASTA alignment"""
        print(f"\n{'='*80}")
        print(f"Stage 7-9: FASTA Alignment - chr{self.chr_id} ({self.strand} strand)")
        print(f"{'='*80}")
        
        # Check input files
        if not self.input_gff.exists():
            self.logger.warning(f"Input GFF not found: {self.input_gff}")
            return StageResult(success=False, message="Input GFF missing", num_candidates=0, output_files=[])
        
        if not self.input_fa.exists():
            self.logger.warning(f"Input FASTA not found: {self.input_fa}")
            return StageResult(success=False, message="Input FASTA missing", num_candidates=0, output_files=[])
        
        # Check protein FASTA
        if not hasattr(self.config, 'protein_fasta') or not os.path.exists(self.config.protein_fasta):
            self.logger.error("Protein FASTA not specified or not found")
            return StageResult(success=False, message="Protein FASTA missing", num_candidates=0, output_files=[])
        
        print(f"Input GFF:  {self.input_gff}")
        print(f"Input FASTA: {self.input_fa}")
        print(f"Protein DB: {self.config.protein_fasta}")
        print(f"Output log: {self.output_log}")
        print(f"Output pickle: {self.output_pickle}")
        
        # Process alignments
        try:
            num_alignments = self.aligner.process_chromosome(
                self.chr_id,
                str(self.input_gff),
                str(self.input_fa),
                self.config.protein_fasta,
                str(self.output_log),
                str(self.output_pickle)
            )
            
            print(f"\n✓ FASTA alignment complete")
            print(f"  Alignments performed: {num_alignments}")
            print(f"  Log file: {self.output_log}")
            print(f"  Mapping file: {self.output_pickle}")
            
            return StageResult(
                success=True,
                message="FASTA alignment complete",
                num_candidates=num_alignments,
                output_files=[str(self.output_log), str(self.output_pickle)]
            )
        
        except Exception as e:
            self.logger.error(f"Error during FASTA alignment: {e}")
            import traceback
            traceback.print_exc()
            return StageResult(
                success=False,
                message=f"Error: {e}",
                num_candidates=0,
                output_files=[]
            )


if __name__ == '__main__':
    print("FastaAlignStage module loaded successfully")

