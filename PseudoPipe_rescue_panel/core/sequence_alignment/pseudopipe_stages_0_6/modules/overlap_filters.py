#!/usr/bin/env python
"""
Overlap Filters Module

Filters pseudogene candidates that overlap with:
1. Known protein-coding exons (from GENCODE GTF)
2. Existing pseudogenes (from PseudoPipe output)

This module is adapted from 4_additional_filtering_pipeline.py
"""

import os
from typing import Dict, List, Tuple


class OverlapFilter:
    """Filter pseudogene candidates based on genomic overlaps"""
    
    def __init__(self, buffer_size=30):
        """
        Initialize overlap filter
        
        Args:
            buffer_size: Buffer zone around regions for overlap detection (default: 30 bp)
        """
        self.buffer_size = buffer_size
        self.gencode_exons = {}
        self.existing_pseudogenes = {}
    
    def parse_gencode_exons(self, gtf_path, protein_coding_only=True):
        """
        Parse GENCODE GTF file to extract exon coordinates
        
        Args:
            gtf_path: Path to GENCODE GTF file
            protein_coding_only: Only extract protein-coding exons (default: True)
            
        Returns:
            dict: {chromosome: [(start, end), ...]}
        """
        print(f"Parsing GENCODE GTF file: {gtf_path}")
        
        exons = {}
        
        with open(gtf_path, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                
                fields = line.strip().split('\t')
                if len(fields) < 9:
                    continue
                
                # Only process exon features
                feature_type = fields[2]
                if feature_type != 'exon':
                    continue
                
                # Check if protein-coding (if required)
                attributes = fields[8]
                if protein_coding_only and 'gene_type "protein_coding"' not in attributes:
                    continue
                
                # Extract coordinates
                chrom = fields[0]
                # Normalize chromosome name: remove 'chr' prefix if present
                chrom = chrom.replace('chr', '')
                start = int(fields[3])
                end = int(fields[4])
                
                if chrom not in exons:
                    exons[chrom] = []
                
                exons[chrom].append((start, end))
        
        # Sort exons by start position for efficient overlap checking
        for chrom in exons:
            exons[chrom].sort()
        
        self.gencode_exons = exons
        total_exons = sum(len(exons[chrom]) for chrom in exons)
        print(f"Extracted {total_exons} protein-coding exons")
        
        return exons
    
    def parse_existing_pseudogenes(self, pseudogene_path):
        """
        Parse existing pseudogene file (PseudoPipe output format)
        
        Expected format: chr start end strand query frac ident stop type
        
        Args:
            pseudogene_path: Path to PseudoPipe output file
            
        Returns:
            dict: {chromosome: [(start, end), ...]}
        """
        print(f"Parsing existing pseudogenes file: {pseudogene_path}")
        
        pseudogenes = {}
        
        with open(pseudogene_path, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                
                fields = line.strip().split('\t')
                if len(fields) < 4:
                    continue
                
                chrom = fields[0]
                start = int(fields[1])
                end = int(fields[2])
                
                if chrom not in pseudogenes:
                    pseudogenes[chrom] = []
                
                pseudogenes[chrom].append((start, end))
        
        # Sort pseudogenes by start position
        for chrom in pseudogenes:
            pseudogenes[chrom].sort()
        
        self.existing_pseudogenes = pseudogenes
        total_pseudogenes = sum(len(pseudogenes[chrom]) for chrom in pseudogenes)
        print(f"Extracted {total_pseudogenes} existing pseudogenes")
        
        return pseudogenes
    
    def check_overlap(self, chrom, start, end, region_dict):
        """
        Check if candidate overlaps with any region in the dictionary
        
        Args:
            chrom: Chromosome name
            start: Start position of candidate
            end: End position of candidate
            region_dict: Dict of {chromosome: [(start, end), ...]}
            
        Returns:
            bool: True if overlap detected
        """
        # Expand candidate region by buffer
        expanded_start = start - self.buffer_size
        expanded_end = end + self.buffer_size
        
        # Get regions for this chromosome
        if chrom not in region_dict:
            return False
        
        regions = region_dict[chrom]
        
        # Check for overlap with any region
        for region_start, region_end in regions:
            # Overlap condition: ranges intersect
            if expanded_start <= region_end and expanded_end >= region_start:
                return True
        
        return False
    
    def overlaps_gencode(self, chrom, start, end):
        """
        Check if candidate overlaps with GENCODE exons
        
        Args:
            chrom: Chromosome name
            start: Start position
            end: End position
            
        Returns:
            bool: True if overlaps
        """
        return self.check_overlap(chrom, start, end, self.gencode_exons)
    
    def overlaps_existing_pseudogene(self, chrom, start, end):
        """
        Check if candidate overlaps with existing pseudogenes
        
        Args:
            chrom: Chromosome name
            start: Start position
            end: End position
            
        Returns:
            bool: True if overlaps
        """
        return self.check_overlap(chrom, start, end, self.existing_pseudogenes)
    
    def filter_candidate(self, chrom, start, end, filter_gencode=True, filter_pseudogenes=True):
        """
        Check if candidate should be filtered out
        
        Args:
            chrom: Chromosome name
            start: Start position
            end: End position
            filter_gencode: Apply GENCODE filter (default: True)
            filter_pseudogenes: Apply existing pseudogene filter (default: True)
            
        Returns:
            tuple: (should_filter, reason)
                   should_filter: bool, True if candidate should be filtered
                   reason: str, reason for filtering ('gencode', 'pseudogene', or None)
        """
        if filter_gencode and self.overlaps_gencode(chrom, start, end):
            return (True, 'gencode')
        
        if filter_pseudogenes and self.overlaps_existing_pseudogene(chrom, start, end):
            return (True, 'pseudogene')
        
        return (False, None)
    
    def filter_candidates(self, candidates, filter_gencode=True, filter_pseudogenes=True):
        """
        Filter a list of candidates
        
        Args:
            candidates: List of candidate dicts with keys: 'chr', 'start', 'end'
            filter_gencode: Apply GENCODE filter
            filter_pseudogenes: Apply existing pseudogene filter
            
        Returns:
            tuple: (passed_candidates, filtered_candidates, filter_reasons)
                   passed_candidates: List of candidates that passed
                   filtered_candidates: List of candidates that were filtered
                   filter_reasons: Dict of {candidate_id: reason}
        """
        passed = []
        filtered = []
        reasons = {}
        
        for i, candidate in enumerate(candidates):
            chrom = candidate['chr']
            start = candidate['start']
            end = candidate['end']
            
            should_filter, reason = self.filter_candidate(
                chrom, start, end, filter_gencode, filter_pseudogenes
            )
            
            if should_filter:
                filtered.append(candidate)
                reasons[i] = reason
            else:
                passed.append(candidate)
        
        return passed, filtered, reasons


def main():
    """Example usage"""
    import sys
    
    if len(sys.argv) < 3:
        print("Usage: overlap_filters.py <gencode_gtf> <existing_pseudogenes>")
        print("Example: overlap_filters.py gencode.gtf pseudopipe_output.txt")
        sys.exit(1)
    
    gencode_gtf = sys.argv[1]
    pseudogene_file = sys.argv[2]
    
    # Initialize filter
    overlap_filter = OverlapFilter()
    
    # Load reference data
    overlap_filter.parse_gencode_exons(gencode_gtf)
    overlap_filter.parse_existing_pseudogenes(pseudogene_file)
    
    # Test with example candidates
    test_candidates = [
        {'chr': '1', 'start': 1000000, 'end': 1001000},
        {'chr': '2', 'start': 2000000, 'end': 2001000},
        {'chr': 'X', 'start': 3000000, 'end': 3001000},
    ]
    
    print("\nTesting candidates...")
    for candidate in test_candidates:
        should_filter, reason = overlap_filter.filter_candidate(
            candidate['chr'], candidate['start'], candidate['end']
        )
        status = "FILTERED" if should_filter else "PASSED"
        print(f"  {candidate['chr']}:{candidate['start']}-{candidate['end']}: {status} ({reason})")


if __name__ == '__main__':
    main()

