"""
Genome-wide Borderline Pseudogene Analysis Pipeline - Modules

This package contains modular components for the genome-wide borderline pseudogene
identification pipeline, adapted from PseudoPipe architecture.

Modules:
- blast_processor: Reorganize BLAST output by chromosome and strand
- overlap_removal: Remove overlapping hits from the same query
- hit_merging: Merge adjacent hits that belong to the same pseudogene
- tfasty36_parser: Parse tfasty36 output and calculate identity/coverage
- pseudogene_classifier: Classify pseudogenes into types (PSSD, DUP, FRAG, etc.)
- overlap_filters: Filter candidates overlapping with known genes/pseudogenes
"""

__version__ = "1.0.0"
__author__ = "XY264"

from . import blast_processor
from . import overlap_removal
from . import hit_merging
from . import tfasty36_parser
from . import pseudogene_classifier
from . import overlap_filters

__all__ = [
    'blast_processor',
    'overlap_removal',
    'hit_merging',
    'tfasty36_parser',
    'pseudogene_classifier',
    'overlap_filters'
]

