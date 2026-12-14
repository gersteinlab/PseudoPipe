#!/usr/bin/env python3
"""
Genome-Wide Pipeline Runner

Orchestrates all PseudoPipe stages per (chromosome, strand) with parallel execution.
Follows PseudoPipe's architecture: sequential stages, parallel chromosomes.

Usage:
    python genome_wide_runner.py --config config.yaml
    python genome_wide_runner.py --config config.yaml --dry-run
    python genome_wide_runner.py --config config.yaml --chromosomes 21 22
"""

import os
import argparse
import sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from typing import List, Optional
import logging
import time

# Import base stage interface
from base_stage import BaseStage, StageResult

# Import all stage modules (will be implemented progressively)
from modules.stages.blast_processor_stage import BlastProcessorStage
from modules.stages.filter_ensembl_gene_stage import FilterEnsemblGeneStage
from modules.stages.remove_overlap_same_query_stage import RemoveOverlapSameQueryStage
from modules.stages.merge_matches_same_query_stage import MergeMatchesSameQueryStage
from modules.stages.remove_overlap_all_query_stage import RemoveOverlapAllQueryStage
from modules.stages.extend_matches_stage import ExtendMatchesStage
from modules.stages.fasta_align_stage import FastaAlignStage
from modules.stages.parse_fasta_alignment_stage import ParseFastaAlignmentStage
from modules.stages.cleanup_fasta1_stage import CleanupFasta1Stage
from modules.stages.cleanup_fasta2_stage import CleanupFasta2Stage
from modules.stages.cleanup_fasta3_stage import CleanupFasta3Stage
from modules.stages.check_polya_stage import CheckPolyaStage
from modules.stages.make_exons_stage import MakeExonsStage
from modules.stages.make_genes_all_stage import MakeGenesAllStage


@dataclass
class PipelineConfig:
    """
    Pipeline configuration
    
    Holds all paths, parameters, and settings needed by stages
    """
    output_dir: str
    protein_fasta: str
    genome_dir: str
    blast_dirs: List[str]
    blast_pattern: str
    ensembl_gtf: Optional[str] = None
    gencode_gtf: Optional[str] = None
    existing_pseudogenes: Optional[str] = None
    chromosomes: List[str] = None
    workers: int = 8
    tfasty36_path: str = 'tfasty36'
    
    # PseudoPipe thresholds
    evalue_cutoff: float = 1e-4
    identity_cutoff: float = 0.40
    coverage_cutoff: float = 0.70
    
    # BLAST-level filtering control (see docs/blast_level_hyperparameters.md)
    # When True: skips E-value/score filtering in Stages 0 and 3, keeping more marginal hits
    # Ensembl exon masking (Stage 2) and redundancy pruning (Stages 3-5) are always applied
    skip_blast_score_filtering: bool = False

    # Stage control: skip all stages before this 1-based index.
    # Use --start-stage 7 to jump straight to TFASTY when gff/extended files
    # are already present (e.g. from an MMseqs2 pre-filter run).
    start_stage: int = 1
    
    # SLURM job array settings (for parallel TFASTY stage)
    tfasty_chunk_size: int = 200           # Sequences per array task
    tfasty_max_concurrent: int = 50        # Max concurrent SLURM tasks (throttle)
    slurm_partition: str = os.environ.get('PPR_ARRAY_PARTITION', 'pi_gerstein')   # SLURM partition for job arrays
    tfasty_time_limit: str = '02:00:00'    # Time limit per array task
    tfasty_mem_per_cpu: str = '5G'         # Memory per CPU (tunable for queue optimization)
    
    def __post_init__(self):
        """Validate configuration"""
        if self.chromosomes is None:
            # Default: autosomes + sex chromosomes
            self.chromosomes = [str(i) for i in range(1, 23)] + ['X', 'Y']
        
        # Ensure output directory exists
        Path(self.output_dir).mkdir(parents=True, exist_ok=True)
        
        # For genome-wide runs (many chromosomes), reduce workers to avoid
        # overwhelming SLURM with too many concurrent job array submissions
        if len(self.chromosomes) > 10 and self.workers > 4:
            # Auto-reduce workers for large runs (Option A strategy)
            pass  # User can override via --workers; just document the recommendation


class GenomeWideRunner:
    """
    Main pipeline orchestrator
    
    Manages execution of all PseudoPipe stages across chromosomes with parallelization.
    Each (chromosome, strand) pair runs independently through all stages.
    """
    
    # Key stages for count tracking (stage index, name, file pattern for counting)
    COUNT_CHECKPOINTS = {
        6: ('TFASTY_Input', 'gff/extended/{chr_id}.extended.gff'),
        7: ('TFASTY_Output', 'step_3/{chr_id}.fasta.raw.gff'),
        14: ('Final_Genes', 'pgenes/{chr_id}.sptrembl.all.gff'),
    }
    
    def __init__(self, config: PipelineConfig, dry_run: bool = False):
        """
        Initialize runner
        
        Args:
            config: Pipeline configuration
            dry_run: If True, only print what would be executed
        """
        self.config = config
        self.dry_run = dry_run
        
        # Track counts per (chr, strand) at key stages
        self.stage_counts = {}
        
        # Set up logging
        self.logger = self._setup_logging()
        
        # Define stage order (following PseudoPipe's runScripts.py)
        self.stage_classes = [
            # Stage 0: BLAST processing
            BlastProcessorStage,
            
            # Stage 2: Filter known genes
            FilterEnsemblGeneStage,
            
            # Stage 3: Remove overlaps (same query)
            RemoveOverlapSameQueryStage,
            
            # Stage 4: Merge adjacent hits
            MergeMatchesSameQueryStage,
            
            # Stage 5: Remove overlaps (all queries)
            RemoveOverlapAllQueryStage,
            
            # Stage 6: Extend matches for alignment
            ExtendMatchesStage,
            
            # Steps 7-9: FASTA alignment
            FastaAlignStage,
            
            # Step 10: Parse FASTA alignment
            ParseFastaAlignmentStage,
            
            # Steps 11a-c: Cleanup iterations
            CleanupFasta1Stage,
            CleanupFasta2Stage,
            CleanupFasta3Stage,
            
            # Step 12: Check polyA tails
            CheckPolyaStage,
            
            # Step 13: Make exons (calculate disablement metrics)
            MakeExonsStage,
            
            # Step 14: Make genes (final .all.gff + subsets)
            MakeGenesAllStage,
        ]
        
        self.logger.info(f"Initialized GenomeWideRunner with {len(self.stage_classes)} stages")
        self.logger.info(f"Chromosomes: {self.config.chromosomes}")
        self.logger.info(f"Workers: {self.config.workers}")
        self.logger.info(f"Dry run: {self.dry_run}")
    
    def _setup_logging(self):
        """Set up main pipeline logging"""
        log_file = Path(self.config.output_dir) / 'pipeline.log'
        log_file.parent.mkdir(parents=True, exist_ok=True)
        
        logger = logging.getLogger('GenomeWideRunner')
        logger.setLevel(logging.INFO)
        logger.handlers = []
        
        # File handler
        fh = logging.FileHandler(log_file)
        fh.setLevel(logging.INFO)
        
        # Console handler
        ch = logging.StreamHandler(sys.stdout)
        ch.setLevel(logging.INFO)
        
        # Formatter
        formatter = logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s')
        fh.setFormatter(formatter)
        ch.setFormatter(formatter)
        
        logger.addHandler(fh)
        logger.addHandler(ch)
        
        return logger
    
    def _count_gff_records(self, filepath: Path) -> int:
        """Count non-comment, non-header lines in a GFF file"""
        if not filepath.exists():
            return 0
        count = 0
        with open(filepath, 'r') as f:
            for line in f:
                if not line.startswith('#') and line.strip():
                    count += 1
        # Subtract 1 for header line if it exists (no # prefix)
        if count > 0:
            with open(filepath, 'r') as f:
                first_line = f.readline()
                if first_line and not first_line.startswith('#') and '\t' in first_line:
                    # Check if first non-comment line looks like a header
                    fields = first_line.strip().split('\t')
                    if len(fields) > 0 and fields[0].lower() in ['seqname', 'seqid', 'chr', 'chromosome']:
                        count -= 1
        return count
    
    def _count_classification_breakdown(self, filepath: Path) -> dict:
        """Get classification breakdown from final GFF"""
        breakdown = {}
        if not filepath.exists():
            return breakdown
        with open(filepath, 'r') as f:
            header = None
            for line in f:
                if line.startswith('#'):
                    continue
                fields = line.strip().split('\t')
                if header is None:
                    # First line is header, find classification column (usually column 29)
                    header = fields
                    class_col = None
                    for i, col in enumerate(header):
                        if col.lower() in ['type', 'classification', 'class']:
                            class_col = i
                            break
                    if class_col is None and len(header) >= 29:
                        class_col = 28  # 0-indexed column 29
                    continue
                if class_col is not None and len(fields) > class_col:
                    cls = fields[class_col]
                    breakdown[cls] = breakdown.get(cls, 0) + 1
        return breakdown
    
    def _write_count_summary(self):
        """Write count summary to run_metrics.txt"""
        metrics_file = Path(self.config.output_dir) / 'run_metrics.txt'
        
        summary_lines = [
            "",
            "=" * 78,
            "STAGE COUNT SUMMARY",
            "=" * 78,
            "",
            "Expected data flow:",
            "  - TFASTY_Input → TFASTY_Output: Should be ~1:1 (alignment per sequence)",
            "  - TFASTY_Output → Final_Genes: Many:1 (exons merge into genes)",
            "",
        ]
        
        # Per-chromosome summary
        total_input = 0
        total_output = 0
        total_genes = 0
        total_classification = {}
        
        for (chr_id, strand), counts in sorted(self.stage_counts.items()):
            tfasty_in = counts.get('TFASTY_Input', 0)
            tfasty_out = counts.get('TFASTY_Output', 0)
            final = counts.get('Final_Genes', 0)
            
            total_input += tfasty_in
            total_output += tfasty_out
            total_genes += final
            
            # Calculate ratios
            ratio_tfasty = f"{tfasty_out/tfasty_in*100:.1f}%" if tfasty_in > 0 else "N/A"
            ratio_agg = f"{final/tfasty_out*100:.1f}%" if tfasty_out > 0 else "N/A"
            
            summary_lines.append(f"chr{chr_id}_{strand}:")
            summary_lines.append(f"  TFASTY Input:  {tfasty_in:>6}")
            summary_lines.append(f"  TFASTY Output: {tfasty_out:>6} ({ratio_tfasty} of input)")
            summary_lines.append(f"  Final Genes:   {final:>6} ({ratio_agg} of TFASTY output)")
            
            # Classification breakdown
            cls_breakdown = counts.get('classification', {})
            if cls_breakdown:
                for cls, cnt in sorted(cls_breakdown.items(), key=lambda x: -x[1]):
                    summary_lines.append(f"    {cls}: {cnt}")
                    total_classification[cls] = total_classification.get(cls, 0) + cnt
            summary_lines.append("")
        
        # Totals
        summary_lines.append("-" * 40)
        summary_lines.append("TOTALS:")
        summary_lines.append(f"  TFASTY Input:  {total_input:>6}")
        summary_lines.append(f"  TFASTY Output: {total_output:>6} ({total_output/total_input*100:.1f}% of input)" if total_input > 0 else f"  TFASTY Output: {total_output:>6}")
        summary_lines.append(f"  Final Genes:   {total_genes:>6}")
        summary_lines.append("")
        summary_lines.append("Classification totals:")
        for cls, cnt in sorted(total_classification.items(), key=lambda x: -x[1]):
            summary_lines.append(f"  {cls}: {cnt}")
        
        # Check for potential issues
        if total_input > 0 and total_output / total_input < 0.9:
            summary_lines.append("")
            summary_lines.append("⚠️  WARNING: TFASTY output is <90% of input!")
            summary_lines.append("    This may indicate incomplete job array execution.")
            summary_lines.append("    Check SLURM logs for failed tasks.")
        
        summary_lines.append("")
        
        # Write to metrics file
        with open(metrics_file, 'a') as f:
            f.write('\n'.join(summary_lines))
        
        # Also log to pipeline.log
        self.logger.info("\n" + "\n".join(summary_lines))
    
    def run_pipeline(self):
        """
        Run complete pipeline across all chromosomes in parallel
        
        Returns:
            dict: Results summary {(chr_id, strand): success}
        """
        self.logger.info("="*80)
        self.logger.info("GENOME-WIDE MARGINAL PSEUDOGENE PIPELINE")
        self.logger.info("="*80)
        self.logger.info(f"Output directory: {self.config.output_dir}")
        
        start_time = time.time()
        
        # Generate all (chromosome, strand) pairs
        tasks = [(chr_id, strand) 
                 for chr_id in self.config.chromosomes 
                 for strand in ['plus', 'minus']]
        
        self.logger.info(f"Total tasks: {len(tasks)} ({len(self.config.chromosomes)} chromosomes × 2 strands)")
        
        results = {}
        
        if self.dry_run:
            # Dry run: just print what would be executed
            self.logger.info("\n[DRY RUN MODE] - No actual execution")
            for chr_id, strand in tasks:
                self.logger.info(f"\nWould process chr{chr_id}_{strand}:")
                for i, stage_cls in enumerate(self.stage_classes, 1):
                    self.logger.info(f"  Step {i}: {stage_cls.__name__}")
            return results
        
        # Parallel execution
        with ProcessPoolExecutor(max_workers=self.config.workers) as executor:
            # Submit all tasks
            future_to_task = {
                executor.submit(self._run_chromosome_strand, chr_id, strand): (chr_id, strand)
                for chr_id, strand in tasks
            }
            
            # Process completed tasks
            completed = 0
            for future in as_completed(future_to_task):
                chr_id, strand = future_to_task[future]
                completed += 1
                
                try:
                    success, counts = future.result()
                    results[(chr_id, strand)] = success
                    # Aggregate counts from subprocess
                    self.stage_counts[(chr_id, strand)] = counts
                    status = "SUCCESS" if success else "FAILED"
                    self.logger.info(f"[{completed}/{len(tasks)}] chr{chr_id}_{strand}: {status}")
                except Exception as e:
                    self.logger.error(f"[{completed}/{len(tasks)}] chr{chr_id}_{strand}: ERROR - {e}")
                    results[(chr_id, strand)] = False
        
        # Summary
        elapsed = time.time() - start_time
        successes = sum(1 for v in results.values() if v)
        failures = len(results) - successes
        
        self.logger.info("\n" + "="*80)
        self.logger.info("PIPELINE COMPLETE")
        self.logger.info("="*80)
        self.logger.info(f"Total tasks: {len(results)}")
        self.logger.info(f"Successful: {successes}")
        self.logger.info(f"Failed: {failures}")
        self.logger.info(f"Time elapsed: {elapsed:.1f}s ({elapsed/60:.1f}m)")
        
        # Write stage count summary
        if self.stage_counts:
            self._write_count_summary()
        
        return results
    
    def _run_chromosome_strand(self, chr_id: str, strand: str) -> tuple:
        """
        Run all stages for one (chromosome, strand) pair
        
        This is executed in a separate process for parallel execution.
        Follows PseudoPipe's sequential stage execution.
        
        Args:
            chr_id: Chromosome identifier
            strand: 'plus' or 'minus'
        
        Returns:
            tuple: (success: bool, counts: dict) - success flag and stage counts
        """
        task_id = f"chr{chr_id}_{strand}"
        local_counts = {}  # Track counts locally in subprocess
        
        for i, stage_cls in enumerate(self.stage_classes, 1):
            stage_name = stage_cls.__name__

            # --start-stage: skip stages before the requested start index
            if i < self.config.start_stage:
                # Use a minimal logger since the stage object may try to create dirs
                import logging as _logging
                _log = _logging.getLogger(f"skip_{stage_name}_{chr_id}_{strand}")
                if not _log.handlers:
                    _log.addHandler(_logging.StreamHandler(sys.stdout))
                    _log.setLevel(_logging.INFO)
                _log.info(f"[{i}/{len(self.stage_classes)}] {stage_name}: Skipped (--start-stage {self.config.start_stage})")
                # Still record checkpoint counts for skipped stages (e.g. TFASTY_Input at
                # stage 6 when --start-stage 7 reads pre-built extended files). Without this
                # the completeness ratio TFASTY_Output/TFASTY_Input is reported as 0 and a
                # silently-incomplete TFASTY array goes unnoticed.
                self._collect_stage_count(chr_id, strand, i, local_counts, _log)
                continue
            
            # Instantiate stage
            stage = stage_cls(chr_id, strand, self.config)
            
            # Check if already completed (checkpointing)
            if stage.is_complete():
                stage.logger.info(f"[{i}/{len(self.stage_classes)}] {stage_name}: Already complete (skipping)")
                # Still collect counts for completed stages
                self._collect_stage_count(chr_id, strand, i, local_counts, stage.logger)
                continue
            
            # Run stage
            stage.logger.info(f"[{i}/{len(self.stage_classes)}] {stage_name}: Starting...")
            
            try:
                result = stage.run()
                
                if result and result.success:
                    stage.mark_complete()
                    stage.logger.info(f"[{i}/{len(self.stage_classes)}] {stage_name}: Complete ({result.num_candidates} candidates)")
                    
                    # Collect counts at key checkpoints
                    self._collect_stage_count(chr_id, strand, i, local_counts, stage.logger)
                else:
                    stage.logger.error(f"[{i}/{len(self.stage_classes)}] {stage_name}: Failed - {result.message if result else 'Unknown error'}")
                    return (False, local_counts)
                    
            except Exception as e:
                stage.logger.error(f"[{i}/{len(self.stage_classes)}] {stage_name}: Exception - {e}", exc_info=True)
                return (False, local_counts)
        
        return (True, local_counts)
    
    def _collect_stage_count(self, chr_id: str, strand: str, stage_idx: int, local_counts: dict, logger):
        """Collect counts at key checkpoints (called from subprocess)"""
        if stage_idx not in self.COUNT_CHECKPOINTS:
            return
        
        checkpoint_name, file_pattern = self.COUNT_CHECKPOINTS[stage_idx]
        filepath = Path(self.config.output_dir) / 'pgenes' / strand / file_pattern.format(chr_id=chr_id)
        
        count = self._count_gff_records(filepath)
        local_counts[checkpoint_name] = count
        
        logger.info(f"  [COUNT] {checkpoint_name}: {count} records")
        
        # For final stage, also get classification breakdown
        if stage_idx == 14:
            breakdown = self._count_classification_breakdown(filepath)
            local_counts['classification'] = breakdown
            if breakdown:
                breakdown_str = ', '.join(f"{k}={v}" for k, v in sorted(breakdown.items(), key=lambda x: -x[1]))
                logger.info(f"  [COUNT] Classification: {breakdown_str}")
    
    def get_status(self):
        """
        Get completion status of all tasks
        
        Returns:
            dict: Status summary
        """
        status = {}
        
        for chr_id in self.config.chromosomes:
            for strand in ['plus', 'minus']:
                task_status = []
                for stage_cls in self.stage_classes:
                    stage = stage_cls(chr_id, strand, self.config)
                    task_status.append({
                        'stage': stage_cls.__name__,
                        'complete': stage.is_complete()
                    })
                status[(chr_id, strand)] = task_status
        
        return status


def main():
    """Main entry point"""
    parser = argparse.ArgumentParser(
        description='Genome-wide marginal pseudogene identification pipeline',
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    
    parser.add_argument('--output-dir', required=True, help='Output directory')
    parser.add_argument('--protein-fasta', required=True, help='Protein FASTA file')
    parser.add_argument('--genome-dir', required=True, help='Genome directory (per-chromosome FASTA files)')
    parser.add_argument('--blast-dirs', required=True, nargs='+', help='BLAST output directories')
    parser.add_argument('--blast-pattern', default='split.*\\.Out', help='BLAST file pattern')
    parser.add_argument('--ensembl-gtf', help='Ensembl GTF file (for gene masking)')
    parser.add_argument('--gencode-gtf', help='GENCODE GTF file (for overlap filtering)')
    parser.add_argument('--existing-pseudogenes', help='Existing pseudogenes file')
    parser.add_argument('--chromosomes', nargs='+', help='Chromosomes to process (default: 1-22,X,Y)')
    parser.add_argument('--workers', type=int, default=8, 
                        help='Number of parallel workers (recommend 4-8 for genome-wide runs)')
    parser.add_argument('--tfasty36-path', default='tfasty36', help='Path to tfasty36 executable')
    parser.add_argument('--dry-run', action='store_true', help='Print execution plan without running')
    
    # SLURM job array options (for parallel TFASTY stage)
    parser.add_argument('--tfasty-chunk-size', type=int, default=200,
                        help='Sequences per SLURM array task (default: 200)')
    parser.add_argument('--tfasty-max-concurrent', type=int, default=50,
                        help='Max concurrent SLURM array tasks (default: 50)')
    parser.add_argument('--slurm-partition', default=os.environ.get('PPR_ARRAY_PARTITION', 'pi_gerstein'),
                        help='SLURM partition for job arrays (default: pi_gerstein)')
    parser.add_argument('--tfasty-time-limit', default='02:00:00',
                        help='Time limit per array task (default: 02:00:00)')
    parser.add_argument('--tfasty-mem-per-cpu', default='5G',
                        help='Memory per CPU for array tasks (default: 5G). '
                             'Tunable: try 3G-8G to optimize queue time vs reliability.')
    
    # BLAST-level filtering control
    parser.add_argument('--skip-blast-score-filtering', action='store_true',
                        help='Skip E-value/score thresholds in Stages 0 and 3. '
                             'Keeps more marginal hits for TFASTY realignment. '
                             'Ensembl exon masking and redundancy pruning still apply.')
    
    # Stage control
    parser.add_argument('--start-stage', type=int, default=1, metavar='N',
                        help='Start execution from this 1-based stage index, skipping all earlier '
                             'stages. Stage order: 1=BlastProcessor, 2=FilterEnsembl, '
                             '3=RemoveOverlapSameQuery, 4=MergeMatches, 5=RemoveOverlapAllQuery, '
                             '6=ExtendMatches, 7=FastaAlign (tfasty36), 8=ParseFastaAlignment, '
                             '9=CleanupFasta1, 10=CleanupFasta2, 11=CleanupFasta3, '
                             '12=CheckPolya, 13=MakeExons, 14=MakeGenesAll. '
                             'Use --start-stage 7 when gff/extended files are already present.')
    
    args = parser.parse_args()
    
    # Create configuration
    config = PipelineConfig(
        output_dir=args.output_dir,
        protein_fasta=args.protein_fasta,
        genome_dir=args.genome_dir,
        blast_dirs=args.blast_dirs,
        blast_pattern=args.blast_pattern,
        ensembl_gtf=args.ensembl_gtf,
        gencode_gtf=args.gencode_gtf,
        existing_pseudogenes=args.existing_pseudogenes,
        chromosomes=args.chromosomes,
        workers=args.workers,
        tfasty36_path=args.tfasty36_path,
        # BLAST-level filtering control
        skip_blast_score_filtering=args.skip_blast_score_filtering,
        # Stage control
        start_stage=args.start_stage,
        # SLURM job array settings
        tfasty_chunk_size=args.tfasty_chunk_size,
        tfasty_max_concurrent=args.tfasty_max_concurrent,
        slurm_partition=args.slurm_partition,
        tfasty_time_limit=args.tfasty_time_limit,
        tfasty_mem_per_cpu=args.tfasty_mem_per_cpu
    )
    
    # Run pipeline
    runner = GenomeWideRunner(config, dry_run=args.dry_run)
    results = runner.run_pipeline()
    
    # Exit with error if any tasks failed
    if not all(results.values()):
        sys.exit(1)


if __name__ == '__main__':
    main()

