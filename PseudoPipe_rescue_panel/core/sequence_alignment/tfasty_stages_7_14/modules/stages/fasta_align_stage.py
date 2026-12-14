#!/usr/bin/env python3
"""
Stage 7-9: FASTA Alignment - Run tfasty36 alignment

This module now uses the PARALLELIZED implementation via SLURM job arrays.
The original sequential implementation is preserved in:
- fasta_align_stage_sequential.py (same directory, for fallback)
- legacy/stages/fasta_align_stage_sequential.py (archive)

Output format is IDENTICAL to the original—only runtime changes.

Input: <output_dir>/pgenes/[plus|minus]/gff/extended/chr*.extended.{gff,fa}
Output: <output_dir>/pgenes/[plus|minus]/fastaOut/chr*.fasta.align.log
        <output_dir>/pgenes/[plus|minus]/fastaOut/chr*_fx2seqId.p
"""

# Import the parallel implementation
from modules.stages.fasta_align_stage_parallel import FastaAlignStageParallel

# Export as FastaAlignStage for backwards compatibility
FastaAlignStage = FastaAlignStageParallel


if __name__ == '__main__':
    print("FastaAlignStage module loaded successfully (using parallel implementation)")
