#!/usr/bin/env python3
"""
Base Stage Interface for PseudoPipe-style Pipeline Execution

All stage modules must inherit from BaseStage and implement the run() method.
Each stage operates on one (chromosome, strand) pair and reads/writes files.
"""

from pathlib import Path
import logging
import sys


class BaseStage:
    """
    Base class for all pipeline stages
    
    Each stage:
    - Reads input files from previous stage
    - Processes data
    - Writes output files to designated directory
    - Creates stamp file upon successful completion
    - Logs all operations
    """
    
    def __init__(self, chr_id, strand, config):
        """
        Initialize stage
        
        Args:
            chr_id: Chromosome identifier (e.g., '21', 'X')
            strand: 'plus' or 'minus'
            config: Pipeline configuration object with paths and parameters
        """
        self.chr_id = str(chr_id)
        self.strand = strand
        self.config = config
        self.name = self.__class__.__name__
        
        # Set up logging
        self.logger = self._setup_logging()
    
    def _setup_logging(self):
        """Set up per-stage logging"""
        log_file = self.get_log_file()
        log_file.parent.mkdir(parents=True, exist_ok=True)
        
        # Create logger
        logger = logging.getLogger(f"{self.name}_{self.chr_id}_{self.strand}")
        logger.setLevel(logging.INFO)
        logger.handlers = []  # Clear any existing handlers
        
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
    
    def run(self):
        """
        Execute the stage - MUST be implemented by subclass
        
        Returns:
            bool: True if successful, False otherwise
        """
        raise NotImplementedError(f"{self.name} must implement run() method")
    
    def is_complete(self):
        """
        Check if stage has already been completed successfully
        
        Returns:
            bool: True if stamp file exists
        """
        stamp_file = self.get_stamp_file()
        return stamp_file.exists()
    
    def mark_complete(self):
        """Create stamp file to mark successful completion"""
        stamp_file = self.get_stamp_file()
        stamp_file.parent.mkdir(parents=True, exist_ok=True)
        stamp_file.touch()
        self.logger.info(f"Stage complete: {stamp_file}")
    
    def get_stamp_file(self):
        """
        Get path to stamp file for this stage
        
        Returns:
            Path: Path to stamp file
        """
        stamp_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'stamp'
        return stamp_dir / f"{self.chr_id}.{self.name}.stamp"
    
    def get_log_file(self):
        """
        Get path to log file for this stage
        
        Returns:
            Path: Path to log file
        """
        log_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / 'log'
        return log_dir / f"{self.chr_id}.{self.name}.log"
    
    def get_output_dir(self, subdir):
        """
        Get output directory for this stage
        
        Args:
            subdir: Subdirectory name (e.g., 'gff/remove-overlap-same-query')
        
        Returns:
            Path: Output directory path
        """
        output_dir = Path(self.config.output_dir) / 'pgenes' / self.strand / subdir
        output_dir.mkdir(parents=True, exist_ok=True)
        return output_dir
    
    def check_input_file(self, filepath):
        """
        Check if input file exists and is not empty
        
        Args:
            filepath: Path to input file
            
        Returns:
            bool: True if file exists and has content
        """
        path = Path(filepath)
        if not path.exists():
            self.logger.error(f"Input file not found: {filepath}")
            return False
        if path.stat().st_size == 0:
            self.logger.warning(f"Input file is empty: {filepath}")
            return False
        return True
    
    def __repr__(self):
        return f"{self.name}(chr={self.chr_id}, strand={self.strand})"


class StageResult:
    """
    Result object returned by stages
    
    Provides structured return with success status and optional metadata
    """
    
    def __init__(self, success, message="", num_candidates=0, output_files=None):
        """
        Initialize result
        
        Args:
            success: Whether stage completed successfully
            message: Optional status message
            num_candidates: Number of candidates processed
            output_files: List of output file paths
        """
        self.success = success
        self.message = message
        self.num_candidates = num_candidates
        self.output_files = output_files or []
    
    def __bool__(self):
        return self.success
    
    def __repr__(self):
        status = "SUCCESS" if self.success else "FAILED"
        return f"StageResult({status}, {self.num_candidates} candidates, {len(self.output_files)} files)"

