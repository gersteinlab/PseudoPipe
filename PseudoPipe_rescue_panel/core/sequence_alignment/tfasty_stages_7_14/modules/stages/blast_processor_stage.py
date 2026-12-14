#!/usr/bin/env python3
"""
Stage 0: BLAST Processing - Reorganize raw BLAST output by chromosome and strand

Adapted from PseudoPipe's processBlastOutput.py
Wraps the existing BlastProcessor module for use in the orchestrator framework.

Input: Raw BLAST outputs (split*.Out files)
Output: <output_dir>/blast/processed/chr*_[P|M]_blastHits.sorted (and unsorted version)
"""

import os
import sys
import time
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from base_stage import BaseStage, StageResult
from modules.blast_processor import BlastProcessor


class BlastProcessorStage(BaseStage):
    """
    Stage 0: Process and reorganize BLAST output for a specific (chr, strand) pair
    
    Note: This stage processes ALL raw BLAST files but filters output to only
    the specified chromosome and strand. This matches PseudoPipe's approach.
    """
    
    def __init__(self, chr_id, strand, config):
        super().__init__(chr_id, strand, config)
        self.output_subdir = Path(self.config.output_dir) / 'blast' / 'processed'
        self.output_subdir.mkdir(parents=True, exist_ok=True)
    
    def run(self):
        """Execute BLAST processing for this chromosome/strand"""
        print(f"\n{'='*80}")
        print(f"Stage 0: BLAST Processing - chr{self.chr_id} ({self.strand} strand)")
        print(f"{'='*80}")
        
        # Map strand to file suffix
        strand_suffix = 'P' if self.strand == 'plus' else 'M'
        expected_output = self.output_subdir / f"{self.chr_id}_{strand_suffix}_blastHits.sorted"
        
        # Check if sorted file already exists (from parallel worker processing same chr)
        if expected_output.exists():
            print(f"Sorted output file already exists: {expected_output}")
            print(f"Skipping BLAST processing (already done by another worker)")
            with open(expected_output, 'r') as f:
                line_count = sum(1 for line in f if not line.startswith('#'))
            print(f"  Total hits: {line_count}")
            return StageResult(success=True, message=f"Using existing output", num_candidates=line_count, output_files=[str(expected_output)])
        
        # Use a simple lock file to prevent race conditions when processing same chromosome
        lock_file = self.output_subdir / f".{self.chr_id}_blast_processing.lock"
        
        # Try to acquire lock
        try:
            # Create lock file (atomic operation)
            fd = os.open(str(lock_file), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(fd, f"Processing by {os.getpid()}\n".encode())
            os.close(fd)
            lock_acquired = True
        except FileExistsError:
            lock_acquired = False
        
        if lock_acquired:
            try:
                # Double-check sorted file doesn't exist (another worker might have created it)
                if expected_output.exists():
                    print(f"Sorted output file created by another worker: {expected_output}")
                    with open(expected_output, 'r') as f:
                        line_count = sum(1 for line in f if not line.startswith('#'))
                    return StageResult(success=True, message=f"Using existing output", num_candidates=line_count, output_files=[str(expected_output)])
                
                # Initialize BlastProcessor
                skip_filtering = getattr(self.config, 'skip_blast_score_filtering', False)
                processor = BlastProcessor(
                    protein_fasta=self.config.protein_fasta,
                    output_dir=str(self.output_subdir),
                    evalue_cutoff=1e-4,  # PseudoPipe default
                    skip_score_filtering=skip_filtering
                )
                
                # Process BLAST files, filtering for this chromosome only
                print(f"Processing BLAST files for chromosome {self.chr_id}...")
                
                output_files = processor.process_blast_files(
                    blast_pattern=self.config.blast_pattern,
                    blast_dirs=self.config.blast_dirs,
                    filter_chromosomes=[self.chr_id]  # Filter for this chromosome only
                )
                
                # Verify output file was created for this strand
                expected_key = (self.chr_id, strand_suffix)
                if expected_key not in output_files:
                    print(f"WARNING: No BLAST hits found for chr{self.chr_id} {self.strand} strand")
                    # Create empty sorted file to avoid breaking downstream stages
                    empty_file = self.output_subdir / f"{self.chr_id}_{strand_suffix}_blastHits.sorted"
                    empty_file.touch()
                    print(f"Created empty placeholder: {empty_file}")
                    
                    # Create stamp files for BOTH strands (BLAST processes both at once)
                    self._mark_both_strands_complete()
                    
                    return StageResult(success=True, message="No BLAST hits found", num_candidates=0, output_files=[str(empty_file)])
                else:
                    # Use the SORTED output (process_blast_files creates both unsorted and .sorted)
                    output_path = output_files[expected_key] + '.sorted'
                    print(f"\n✓ BLAST processing complete for chr{self.chr_id} ({self.strand})")
                    print(f"  Output: {output_path}")
                    
                    # Count lines (excluding header)
                    with open(output_path, 'r') as f:
                        line_count = sum(1 for line in f if not line.startswith('#'))
                    print(f"  Total hits: {line_count}")
                    
                    # IMPORTANT: BLAST stage processes BOTH strands at once
                    # Create stamp files for BOTH strands so waiting workers don't timeout
                    self._mark_both_strands_complete()
                    
                    return StageResult(success=True, message="BLAST processing complete", num_candidates=line_count, output_files=[output_path])
            finally:
                # Release lock
                if lock_file.exists():
                    lock_file.unlink()
        else:
            # Another worker is processing, wait for STAMP FILE (not just output file)
            # This ensures the file is fully sorted and ready
            print(f"Another worker is processing chr{self.chr_id}, waiting for completion...")
            stamp_file = self.get_stamp_file()
            max_wait = 300  # 5 minutes
            waited = 0
            while not stamp_file.exists() and waited < max_wait:
                time.sleep(5)
                waited += 5
            
            if stamp_file.exists() and expected_output.exists():
                print(f"✓ Processing completed by another worker (verified via stamp file)")
                with open(expected_output, 'r') as f:
                    line_count = sum(1 for line in f if not line.startswith('#'))
                print(f"  Total hits: {line_count}")
                return StageResult(success=True, message="Waited for parallel worker", num_candidates=line_count, output_files=[str(expected_output)])
            else:
                return StageResult(success=False, message=f"Timeout waiting for chr{self.chr_id} BLAST processing (stamp: {stamp_file.exists()}, output: {expected_output.exists()})")
    
    def _mark_both_strands_complete(self):
        """
        Mark BOTH strands as complete (BLAST processes both strands at once)
        
        This prevents the other strand's worker from timing out waiting for a stamp file
        that would never be created.
        """
        for strand in ['plus', 'minus']:
            stamp_file = Path(self.config.output_dir) / 'pgenes' / strand / 'stamp' / f"{self.chr_id}.{self.name}.stamp"
            stamp_file.parent.mkdir(parents=True, exist_ok=True)
            stamp_file.touch()
            print(f"  Created stamp: {stamp_file}")
    
    def get_output_file(self):
        """Return path to output file for this chr/strand"""
        strand_suffix = 'P' if self.strand == 'plus' else 'M'
        return self.output_subdir / f"{self.chr_id}_{strand_suffix}_blastHits.sorted"


if __name__ == '__main__':
    # Quick test
    print("BlastProcessorStage module loaded successfully")

