#!/usr/bin/env python3
"""
Remove Overlap (All Query) - Remove overlaps between DIFFERENT query proteins

Adapted from PseudoPipe's removeOverlapAllQuery.py
When genes from different queries overlap, keeps the ones with better E-value/score.

This module performs TWO steps:
1. Read collapsed file, determine which genes to keep (based on E-value/score)
2. Output exon-level records for kept genes (from non-collapsed merged file)

Input: 
- <output_dir>/pgenes/[plus|minus]/gff/merged-same-query/chr*.collapsed.gff
- <output_dir>/pgenes/[plus|minus]/gff/merged-same-query/chr*.merged.gff
Output: <output_dir>/pgenes/[plus|minus]/gff/remove-overlap-all-query/chr*.all.query.removed.gff
"""

import os
import sys
from bisect import bisect_left, bisect_right, insort


class OverlapRemoverAll:
    """Remove overlaps between genes from different query proteins"""
    
    def check_overlap(self, bound_str1, bound_str2):
        """
        Check if two exon bound strings overlap
        
        Args:
            bound_str1: Exon bounds like "1000..1500 1600..1888"
            bound_str2: Exon bounds like "1200..1700"
        
        Returns:
            bool: True if overlaps, False otherwise
        """
        if not bound_str1 or not bound_str2:
            return False
        
        # Parse bounds: "1000..1500 1600..1888" → [(1000, 1500), (1600, 1888)]
        try:
            bounds1 = []
            for part in bound_str1.split():
                parts = part.split('..')
                if len(parts) == 2:
                    bounds1.append((int(parts[0]), int(parts[1])))
            
            bounds2 = []
            for part in bound_str2.split():
                parts = part.split('..')
                if len(parts) == 2:
                    bounds2.append((int(parts[0]), int(parts[1])))
            
            if not bounds1 or not bounds2:
                return False
            
            # Check for any overlap between intervals
            for b1_lower, b1_upper in bounds1:
                for b2_lower, b2_upper in bounds2:
                    # Intervals overlap if: b1_lower <= b2_upper AND b2_lower <= b1_upper
                    if b1_lower <= b2_upper and b2_lower <= b1_upper:
                        return True
            
            return False
        except (ValueError, IndexError):
            return False
    
    def process_file(self, collapsed_input_file, exon_input_file, output_file):
        """
        Process GFF files to remove overlaps between different query proteins
        
        Step 1: Read collapsed file and determine which genes to keep
        Step 2: Output exon-level records for kept genes (from non-collapsed file)
        
        This matches PseudoPipe's removeOverlapAllQuery.py logic.
        
        Args:
            collapsed_input_file: Path to collapsed GFF file (*.collapsed.gff)
            exon_input_file: Path to exon-level GFF file (*.merged.gff)
            output_file: Path to write filtered exon-level GFF
        
        Returns:
            Tuple of (num_input_genes, num_output_exons)
        """
        print(f"  Step 1: Processing collapsed file...")
        
        # STEP 1: Read collapsed GFF and determine which genes to keep
        genes = []
        header_line = None
        
        with open(collapsed_input_file, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    header_line = line
                    continue
                
                fields = line.strip().split('\t')
                if len(fields) < 17:
                    continue
                
                gene = {
                    'chr': fields[0],
                    'source': fields[1],
                    'feature': fields[2],
                    'chrom_start': int(fields[3]),
                    'chrom_end': int(fields[4]),
                    'strand': fields[5],
                    'query': fields[6],
                    'gene_id': fields[7],
                    'num_exons': int(fields[8]),
                    'unique_name': fields[9],
                    'query_start': int(fields[10]),
                    'query_end': int(fields[11]),
                    'query_len': int(fields[12]),
                    'frac': float(fields[13]),
                    'expect': fields[14],
                    'score': fields[15],
                    'exon_bound': fields[16]
                }
                genes.append(gene)
        
        print(f"    Read {len(genes)} genes from collapsed file")
        
        # Group genes into clusters by chromosome position
        genes.sort(key=lambda x: x['chrom_start'])
        clusters = []
        current_cluster = []
        last_end = -1
        
        for gene in genes:
            if not current_cluster or gene['chrom_start'] <= last_end:
                # Overlaps with current cluster
                current_cluster.append(gene)
                last_end = max(last_end, gene['chrom_end'])
            else:
                # New cluster
                if current_cluster:
                    clusters.append(current_cluster)
                current_cluster = [gene]
                last_end = gene['chrom_end']
        
        if current_cluster:
            clusters.append(current_cluster)
        
        print(f"    Found {len(clusters)} overlap clusters")
        
        # Determine which genes to keep (store by gene_id root)
        gene_id_hash = {}
        
        for cluster in clusters:
            self._pick_best_from_cluster(cluster, gene_id_hash)
        
        num_kept_genes = len(gene_id_hash)
        print(f"    Kept {num_kept_genes} genes after overlap removal")
        
        # STEP 2: Read exon-level file and output exons from kept genes
        print(f"  Step 2: Outputting exons for kept genes...")
        
        num_output_exons = 0
        with open(exon_input_file, 'r') as in_f, open(output_file, 'w') as out_f:
            # Copy header from exon file
            for line in in_f:
                if line.startswith('#'):
                    out_f.write(line)
                    break
            
            # Process exons
            for line in in_f:
                fields = line.split('\t')
                if len(fields) < 8:
                    continue
                
                # Extract gene_id (remove exon counter if present)
                # Format: ENSP00000123456.1===1 or ENSP00000123456.1===1===2
                gene_id_parts = fields[7].split('===')[:2]  # Take first 2 parts
                gene_id = '==='.join(gene_id_parts)
                
                # Only keep exons from genes in our hash
                if gene_id in gene_id_hash:
                    out_f.write(line)
                    num_output_exons += 1
        
        print(f"    Wrote {num_output_exons} exons from {num_kept_genes} genes")
        
        return len(genes), num_output_exons
    
    @staticmethod
    def _parse_exon_bounds(bound_str):
        """Parse exon bound string into sorted list of (start, end) tuples."""
        intervals = []
        if not bound_str:
            return intervals
        for part in bound_str.split():
            pieces = part.split('..')
            if len(pieces) == 2:
                try:
                    intervals.append((int(pieces[0]), int(pieces[1])))
                except ValueError:
                    continue
        return intervals

    def _pick_best_from_cluster(self, cluster, gene_id_hash):
        """
        Pick best genes from a cluster (those without overlaps with better genes).

        Uses a sorted interval list + binary search so that each overlap check
        is O(log n + k) where k is the (small) number of picked intervals in
        the candidate's range, instead of scanning every picked gene.
        """
        cluster.sort(key=lambda x: (float(x['expect']), -float(x['score'])))

        # Sorted list of (start, end) exon intervals from all picked genes.
        # Picked exons are non-overlapping by construction.
        picked_intervals = []

        for candidate in cluster:
            c_intervals = self._parse_exon_bounds(candidate['exon_bound'])
            if not c_intervals:
                continue

            overlaps = False
            for c_start, c_end in c_intervals:
                # Find the range of picked intervals that *could* overlap
                # [c_start, c_end].  An interval (p_start, p_end) overlaps iff
                # p_start <= c_end AND p_end >= c_start.
                #
                # picked_intervals is sorted by (start, end).
                # bisect_right((c_end, inf)) gives the first index where
                # p_start > c_end  →  everything before it has p_start <= c_end.
                right = bisect_right(picked_intervals, (c_end, float('inf')))
                # bisect_left((c_start,)) gives the first index where
                # p_start >= c_start.  But we also need intervals whose
                # p_start < c_start yet p_end >= c_start, so step back one.
                left = max(0, bisect_left(picked_intervals, (c_start,)) - 1)

                for i in range(left, right):
                    p_start, p_end = picked_intervals[i]
                    if p_start <= c_end and c_start <= p_end:
                        overlaps = True
                        break
                if overlaps:
                    break

            if not overlaps:
                for c_start, c_end in c_intervals:
                    insort(picked_intervals, (c_start, c_end))
                gene_id_hash[candidate['gene_id']] = 1


if __name__ == '__main__':
    print("OverlapRemoverAll module loaded successfully")
