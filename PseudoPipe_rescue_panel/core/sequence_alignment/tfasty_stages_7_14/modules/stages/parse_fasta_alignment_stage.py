#!/usr/bin/env python
"""
Stage 10: Parse FASTA Alignment

Wraps the FastaAlignmentParser module as a pipeline stage.
"""

import sys
from pathlib import Path

# Add parent directories to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))  # For base_stage
sys.path.insert(0, str(Path(__file__).parent.parent))  # For parse_fasta_alignment

from base_stage import BaseStage, StageResult
from parse_fasta_alignment import FastaAlignmentParser


class ParseFastaAlignmentStage(BaseStage):
    """Parse tfasty36 alignment logs and create .fasta.raw.{gff,fa} outputs"""
    
    name = "ParseFastaAlignmentStage"
    
    def __init__(self, chr_id, strand, config):
        super().__init__(chr_id, strand, config)
        
        # Input: FASTA alignment outputs (from Stage 7-9)
        self.fasta_out_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'fastaOut'
        self.align_log = self.fasta_out_dir / f"{self.chr_id}.fasta.align.log"
        self.fx2seqid_pickle = self.fasta_out_dir / f"{self.chr_id}_fx2seqId.p"
        
        # Input: Extended GFF (from Stage 6)
        self.extended_gff_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'extended'
        self.extended_gff = self.extended_gff_dir / f"{self.chr_id}.extended.gff"
        
        # Output: step_3/ directory with .fasta.raw.{gff,fa}
        self.output_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'step_3'
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.output_gff = self.output_dir / f"{self.chr_id}.fasta.raw.gff"
        self.output_fa = self.output_dir / f"{self.chr_id}.fasta.raw.fa"
        
        # Initialize parser
        self.parser = FastaAlignmentParser()
    
    def run(self):
        """
        Run the FASTA alignment parsing stage
        
        Returns:
            StageResult: Success/failure with metadata
        """
        try:
            print(f"\n=== Stage 10: Parse FASTA Alignment (chr{self.chr_id}, {self.strand}) ===")
            
            # Check inputs
            if not self.align_log.exists():
                print(f"  ✗ Input not found: {self.align_log}")
                return StageResult(success=False, message=f"Missing input: {self.align_log}")
            
            if not self.fx2seqid_pickle.exists():
                print(f"  ✗ Input not found: {self.fx2seqid_pickle}")
                return StageResult(success=False, message=f"Missing input: {self.fx2seqid_pickle}")
            
            if not self.extended_gff.exists():
                print(f"  ✗ Input not found: {self.extended_gff}")
                return StageResult(success=False, message=f"Missing input: {self.extended_gff}")
            
            print(f"  Input log: {self.align_log}")
            print(f"  Input pickle: {self.fx2seqid_pickle}")
            print(f"  Input GFF: {self.extended_gff}")
            print(f"  Output GFF: {self.output_gff}")
            print(f"  Output FA: {self.output_fa}")
            
            # Process alignment data
            num_kept = self.parser.process_file(
                extended_gff=self.extended_gff,
                align_log=self.align_log,
                fx2seqid_pickle=self.fx2seqid_pickle,
                output_gff=self.output_gff,
                output_fa=self.output_fa,
                chr_name=self.chr_id
            )
            
            print(f"  ✓ Parsed and filtered {num_kept} matches")
            
            return StageResult(
                success=True,
                message=f"Parsed {num_kept} matches",
                num_candidates=num_kept
            )
        
        except Exception as e:
            print(f"  ✗ Error: {e}")
            import traceback
            traceback.print_exc()
            return StageResult(success=False, message=str(e))
    
    def is_complete(self):
        """Check if this stage has already been completed"""
        return self.get_stamp_file().exists() and self.output_gff.exists() and self.output_fa.exists()


def main():
    """Test the stage directly"""
    import sys
    from argparse import Namespace
    
    if len(sys.argv) < 3:
        print("Usage: parse_fasta_alignment_stage.py <chr_id> <strand> <output_dir>")
        print("Example: parse_fasta_alignment_stage.py 21 plus /path/to/output")
        sys.exit(1)
    
    chr_id = sys.argv[1]
    strand = sys.argv[2]
    output_dir = sys.argv[3] if len(sys.argv) > 3 else './output_pipeline/test_stages_chr21_plus'
    
    config = Namespace(
        output_dir=output_dir,
        protein_fasta=None,  # Not needed for this stage
        genome_dir=None,
        blast_dirs=None,
        gencode_gtf=None
    )
    
    stage = ParseFastaAlignmentStage(chr_id, strand, config)
    result = stage.run()
    
    if result.success:
        stage.mark_complete()
        print(f"\n✓ Stage 10 complete: {result.message}")
    else:
        print(f"\n✗ Stage 10 failed: {result.message}")
        sys.exit(1)


if __name__ == '__main__':
    main()

