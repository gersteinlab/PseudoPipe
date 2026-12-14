#!/usr/bin/env python3
"""
Stage 7-9: FASTA Alignment - Run tfasty36 alignment (PARALLELIZED via SLURM Job Arrays)

Orchestrates parallel tfasty36 alignment by:
1. Splitting match_ids into chunks (manifests)
2. Submitting a SLURM job array where each task processes one chunk
3. Waiting for all tasks to complete
4. Merging partial outputs into final files

Input: <output_dir>/pgenes/[plus|minus]/gff/extended/chr*.extended.{gff,fa}
Output: <output_dir>/pgenes/[plus|minus]/fastaOut/chr*.fasta.align.log
        <output_dir>/pgenes/[plus|minus]/fastaOut/chr*_fx2seqId.p

The output files are IDENTICAL to the sequential version—only runtime changes.
"""

import os
import sys
import pickle
import shutil
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from base_stage import BaseStage, StageResult
from modules.slurm_utils import (
    submit_job_array,
    wait_for_completion,
    check_slurm_available
)


class FastaAlignStageParallel(BaseStage):
    """
    Stage 7-9: Run FASTA alignment (tfasty36) via SLURM job arrays
    
    This stage is functionally identical to FastaAlignStage but runs
    alignments in parallel using SLURM job arrays for faster execution.
    """
    
    def __init__(self, chr_id, strand, config):
        super().__init__(chr_id, strand, config)
        
        # Input: Extended GFF + FASTA files (from Stage 6)
        self.input_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'gff' / 'extended'
        self.input_gff = self.input_dir / f"{self.chr_id}.extended.gff"
        self.input_fa = self.input_dir / f"{self.chr_id}.extended.fa"
        
        # Output: FASTA alignment logs (same as sequential version)
        self.output_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'fastaOut'
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.output_log = self.output_dir / f"{self.chr_id}.fasta.align.log"
        self.output_pickle = self.output_dir / f"{self.chr_id}_fx2seqId.p"
        
        # Parallel processing directories
        self.work_dir = self.output_dir / 'parallel_work' / f'{self.chr_id}_{self.strand}'
        self.manifest_dir = self.work_dir / 'manifests'
        self.temp_dir = self.work_dir / 'temp'
        self.slurm_log_dir = self.work_dir / 'slurm_logs'
        
        # Configuration
        self.chunk_size = getattr(self.config, 'tfasty_chunk_size', 200)
        self.max_concurrent = getattr(self.config, 'tfasty_max_concurrent', 50)
        self.slurm_partition = getattr(self.config, 'slurm_partition', os.environ.get('PPR_ARRAY_PARTITION', 'pi_gerstein'))
        self.slurm_time = getattr(self.config, 'tfasty_time_limit', '02:00:00')
        self.slurm_mem_per_cpu = getattr(self.config, 'tfasty_mem_per_cpu', '5G')
        
        # Pipeline root for script paths
        self.pipeline_root = Path(__file__).parent.parent.parent.resolve()
        self.worker_script = self.pipeline_root / 'scripts' / 'tfasty_worker.sh'
    
    def run(self) -> StageResult:
        """Execute FASTA alignment via parallel job array"""
        print(f"\n{'='*80}")
        print(f"Stage 7-9: FASTA Alignment (PARALLEL) - chr{self.chr_id} ({self.strand})")
        print(f"{'='*80}")
        
        # Check SLURM availability
        if not check_slurm_available():
            self.logger.warning("SLURM not available, falling back to sequential mode")
            return self._run_sequential_fallback()
        
        # Check inputs
        if not self.input_gff.exists():
            self.logger.warning(f"Input GFF not found: {self.input_gff}")
            return StageResult(success=False, message="Input GFF missing", num_candidates=0, output_files=[])
        
        if not self.input_fa.exists():
            self.logger.warning(f"Input FASTA not found: {self.input_fa}")
            return StageResult(success=False, message="Input FASTA missing", num_candidates=0, output_files=[])
        
        if not hasattr(self.config, 'protein_fasta') or not os.path.exists(self.config.protein_fasta):
            self.logger.error("Protein FASTA not specified or not found")
            return StageResult(success=False, message="Protein FASTA missing", num_candidates=0, output_files=[])
        
        if not self.worker_script.exists():
            self.logger.error(f"Worker script not found: {self.worker_script}")
            return StageResult(success=False, message="Worker script missing", num_candidates=0, output_files=[])
        
        print(f"Input GFF:    {self.input_gff}")
        print(f"Input FASTA:  {self.input_fa}")
        print(f"Protein DB:   {self.config.protein_fasta}")
        print(f"Chunk size:   {self.chunk_size}")
        print(f"Max parallel: {self.max_concurrent}")
        
        try:
            # 1. Load match_ids and prepare manifests
            match_ids = self._load_match_ids()
            if not match_ids:
                print("No candidates to align")
                self._write_empty_outputs()
                return StageResult(success=True, message="No candidates", num_candidates=0, 
                                   output_files=[str(self.output_log), str(self.output_pickle)])
            
            num_chunks = self._prepare_manifests(match_ids)
            print(f"\nCreated {num_chunks} chunks ({len(match_ids)} sequences, {self.chunk_size}/chunk)")
            
            # 2. Submit job array
            job_id = self._submit_array(num_chunks)
            if not job_id:
                self.logger.error("Failed to submit job array")
                return StageResult(success=False, message="Job submission failed", num_candidates=0, output_files=[])
            
            print(f"Submitted SLURM job array: {job_id}")
            
            # 3. Wait for completion
            success = wait_for_completion(
                job_id=job_id,
                num_tasks=num_chunks,
                output_dir=str(self.slurm_log_dir),
                poll_interval=30,
                timeout=86400,  # 24 hours
                logger=self.logger
            )
            
            if not success:
                self.logger.error("Job array failed or timed out")
                return StageResult(success=False, message="Job array failed", num_candidates=0, output_files=[])
            
            # 4. Merge outputs
            num_alignments = self._merge_outputs(num_chunks)
            
            # 5. Cleanup temporary files
            self._cleanup_temp_files()
            
            print(f"\n✓ FASTA alignment complete (parallelized)")
            print(f"  Alignments: {num_alignments}")
            print(f"  Log file:   {self.output_log}")
            print(f"  Mapping:    {self.output_pickle}")
            
            return StageResult(
                success=True,
                message=f"FASTA alignment complete ({num_alignments} alignments)",
                num_candidates=num_alignments,
                output_files=[str(self.output_log), str(self.output_pickle)]
            )
            
        except Exception as e:
            self.logger.error(f"Error during parallel FASTA alignment: {e}")
            import traceback
            traceback.print_exc()
            return StageResult(success=False, message=f"Error: {e}", num_candidates=0, output_files=[])
    
    def _load_match_ids(self) -> list:
        """Load all match IDs from extended GFF"""
        match_ids = []
        with open(self.input_gff) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                fields = line.strip().split('\t')
                # Extended GFF format has match_id in column 11 (index 10)
                # Format: chr source type start end strand query query_id exon_rank num_exons match_id ...
                if len(fields) >= 11:
                    match_id = fields[10]  # Column 11 = match_id (e.g., ENSP...===chr===pos)
                    match_ids.append(match_id)
        return match_ids
    
    def _prepare_manifests(self, match_ids: list) -> int:
        """
        Split match_ids into chunks and write manifest files.
        
        Args:
            match_ids: List of all match IDs to process
            
        Returns:
            Number of chunks (manifests) created
        """
        # Create directories
        self.manifest_dir.mkdir(parents=True, exist_ok=True)
        self.temp_dir.mkdir(parents=True, exist_ok=True)
        self.slurm_log_dir.mkdir(parents=True, exist_ok=True)
        
        # Split into chunks
        chunks = [match_ids[i:i+self.chunk_size] 
                  for i in range(0, len(match_ids), self.chunk_size)]
        
        # Write manifest files (1-indexed to match SLURM array task IDs)
        for task_id, chunk in enumerate(chunks, start=1):
            manifest_file = self.manifest_dir / f'chunk_{task_id}.txt'
            with open(manifest_file, 'w') as f:
                f.write('\n'.join(chunk))
        
        return len(chunks)
    
    def _submit_array(self, num_chunks: int) -> str:
        """
        Submit SLURM job array.
        
        Args:
            num_chunks: Number of tasks in the array
            
        Returns:
            Job ID if successful, None otherwise
        """
        tfasty36_path = getattr(self.config, 'tfasty36_path', 'tfasty36')
        
        # Arguments for worker script
        args = [
            self.chr_id,
            self.strand,
            str(self.manifest_dir),
            str(self.input_fa),
            self.config.protein_fasta,
            str(self.temp_dir),
            tfasty36_path,
            str(self.pipeline_root)
        ]
        
        job_id = submit_job_array(
            script_path=str(self.worker_script),
            array_size=num_chunks,
            job_name=f'tfasty_{self.chr_id}_{self.strand}',
            output_dir=str(self.slurm_log_dir),
            time=self.slurm_time,
            mem_per_cpu=self.slurm_mem_per_cpu,
            partition=self.slurm_partition,
            args=args,
            max_concurrent=self.max_concurrent,
            logger=self.logger
        )
        
        return job_id
    
    def _merge_outputs(self, num_chunks: int) -> int:
        """
        Merge partial outputs from all tasks into final files.
        
        Args:
            num_chunks: Number of chunks/tasks
            
        Returns:
            Total number of alignments merged
        """
        print(f"\nMerging outputs from {num_chunks} tasks...")

        # Merge log files (concatenate). Each worker always writes its own
        # chr*.fasta.align.<task_id>.log, so a MISSING log means that array task
        # never finished (e.g. preempted on a scavenge partition). Silently
        # skipping it drops every candidate in that chunk — the exact mechanism
        # that starved ~65% of candidates (incl. IG_TR) in the 2026-05-02 run.
        # Fail loudly instead so the incompleteness cannot go unnoticed.
        missing_tasks = []
        with open(self.output_log, 'w') as outf:
            for task_id in range(1, num_chunks + 1):
                log_file = self.temp_dir / f'chr{self.chr_id}.fasta.align.{task_id}.log'
                if log_file.exists():
                    with open(log_file) as inf:
                        content = inf.read()
                        if content:
                            outf.write(content)
                else:
                    missing_tasks.append(task_id)
        if missing_tasks:
            msg = (f"TFASTY merge incomplete for chr{self.chr_id} {self.strand}: "
                   f"{len(missing_tasks)}/{num_chunks} chunk logs missing "
                   f"(task ids: {missing_tasks[:20]}{'...' if len(missing_tasks) > 20 else ''}). "
                   f"Re-run on a non-preemptible partition or resubmit the missing tasks.")
            self.logger.error(msg)
            raise RuntimeError(msg)
        
        # Merge pickle files (combine dictionaries)
        merged_mapping = {}
        for task_id in range(1, num_chunks + 1):
            pickle_file = self.temp_dir / f'chr{self.chr_id}_fx2seqId.{task_id}.p'
            if pickle_file.exists():
                try:
                    with open(pickle_file, 'rb') as f:
                        partial = pickle.load(f)
                        merged_mapping.update(partial)
                except Exception as e:
                    self.logger.warning(f"Error loading pickle {pickle_file}: {e}")
        
        # Write merged pickle
        with open(self.output_pickle, 'wb') as f:
            pickle.dump(merged_mapping, f, protocol=pickle.HIGHEST_PROTOCOL)
        
        print(f"  Merged {len(merged_mapping)} alignments")
        return len(merged_mapping)
    
    def _cleanup_temp_files(self):
        """Remove temporary work directory."""
        if self.work_dir.exists():
            try:
                shutil.rmtree(self.work_dir)
                print(f"  Cleaned up temp directory: {self.work_dir}")
            except Exception as e:
                self.logger.warning(f"Failed to cleanup temp dir: {e}")
    
    def _write_empty_outputs(self):
        """Write empty output files when there are no candidates."""
        self.output_log.touch()
        with open(self.output_pickle, 'wb') as f:
            pickle.dump({}, f, protocol=pickle.HIGHEST_PROTOCOL)
    
    def _run_sequential_fallback(self) -> StageResult:
        """
        Fall back to sequential execution when SLURM is not available.
        
        This imports and uses the original FastaAlignStage.
        """
        self.logger.info("Running sequential fallback...")
        
        # Import original stage (should be in legacy/ but still importable)
        try:
            from modules.stages.fasta_align_stage_sequential import FastaAlignStage
            sequential_stage = FastaAlignStage(self.chr_id, self.strand, self.config)
            return sequential_stage.run()
        except ImportError:
            # If legacy import fails, try the fasta_align module directly
            from modules.fasta_align import FastaAligner
            
            tfasty36_path = getattr(self.config, 'tfasty36_path', 'tfasty36')
            aligner = FastaAligner(tfasty36_path=tfasty36_path)
            
            num_alignments = aligner.process_chromosome(
                self.chr_id,
                str(self.input_gff),
                str(self.input_fa),
                self.config.protein_fasta,
                str(self.output_log),
                str(self.output_pickle)
            )
            
            return StageResult(
                success=True,
                message=f"Sequential fallback complete ({num_alignments} alignments)",
                num_candidates=num_alignments,
                output_files=[str(self.output_log), str(self.output_pickle)]
            )


# Alias for backwards compatibility with existing imports
FastaAlignStage = FastaAlignStageParallel


if __name__ == '__main__':
    print("FastaAlignStageParallel module loaded successfully")
    print(f"SLURM available: {check_slurm_available()}")

