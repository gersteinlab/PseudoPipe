#!/usr/bin/env python
"""
Overlap Removal Module - Adapted from PseudoPipe's removeOverlapSameQuery.py

Removes overlapping BLAST hits while preserving hits from different parent proteins.
When two hits overlap and come from the same query protein, only the better hit is kept.
When two hits overlap but come from different queries, both may be kept based on E-value criteria.

Input: Sorted BLAST hits per chromosome/strand
Output: Non-overlapping BLAST hits
"""

import os


class OverlapRemover:
    """Remove overlapping BLAST hits from the same query protein"""
    
    # Field indices for parsed BLAST hit
    (QUERY, CHR_ID, IDENT, OVERLAP, POSITIVES, GAPS, STRAND,
     QUERY_START, QUERY_END, QUERY_LEN, MATCH_START, MATCH_END,
     EVAL, SCORE, ORIGINAL) = range(15)
    
    def __init__(self, evalue_cutoff=1e-3, overlap_threshold=30, skip_score_filtering=False):
        """
        Initialize overlap remover
        
        Args:
            evalue_cutoff: E-value threshold for filtering (default: 1e-3, from PseudoPipe)
            overlap_threshold: Minimum overlap in bp to consider removal (default: 30, from PseudoPipe)
            skip_score_filtering: If True, skip E-value threshold filtering (keep all hits)
        """
        self.evalue_cutoff = evalue_cutoff
        self.overlap_threshold = overlap_threshold
        self.skip_score_filtering = skip_score_filtering
    
    @staticmethod
    def _signum(f):
        """Return sign of float: -1, 0, or 1"""
        if f < 0.0:
            return -1
        if f > 0.0:
            return 1
        return 0
    
    def _remove_only_same_query(self, cluster):
        """
        Reduce overlapping hits to non-overlapping set
        
        Strategy (from PseudoPipe):
        1. Sort hits by E-value (best first), then by score (best first)
        2. Process hits from best to worst
        3. Keep a hit if it doesn't significantly overlap with already-picked hits
        4. Exception: Allow overlap with different query if candidate hit has good E-value
        
        Args:
            cluster: List of overlapping hits (each hit is a list of fields)
            
        Returns:
            list: Picked (non-overlapping) hits
        """
        # Sort by E-value (ascending), then by Score (descending)
        # Python's sort is stable, so we sort by score first, then by E-value
        cluster.sort(key=lambda hit: -hit[self.SCORE])  # Sort by score descending
        cluster.sort(key=lambda hit: hit[self.EVAL])    # Then by E-value ascending (stable)
        
        picked = []
        for candidate in cluster:
            c_start, c_end = candidate[self.MATCH_START], candidate[self.MATCH_END]
            
            # Check if candidate overlaps with any already-picked hit
            skip_candidate = False
            for picked_hit in picked:
                p_start, p_end = picked_hit[self.MATCH_START], picked_hit[self.MATCH_END]
                
                # Check for significant overlap (>=30 bp)
                overlap = False
                # Case 1: p completely overlaps c
                overlap |= (c_end <= p_end and c_start >= p_start)
                # Case 2: c completely overlaps p
                overlap |= (c_end >= p_end and c_start <= p_start)
                # Case 3: c overlaps p by 30+ bp
                overlap |= (c_end <= p_end and c_end >= (p_start + self.overlap_threshold - 1))
                # Case 4: p overlaps c by 30+ bp
                overlap |= (c_end >= p_end and c_start <= (p_end - self.overlap_threshold - 1))
                
                if not overlap:
                    continue  # No overlap with this picked hit, check next
                
                # There is overlap. Check if same query or different query.
                if picked_hit[self.QUERY] == candidate[self.QUERY]:
                    # Same query: skip this candidate (picked hit is better)
                    skip_candidate = True
                    break
                
                # Different queries: evaluate based on E-value
                # Allow candidate if it's a really good match (absolute or relative to picked)
                if picked_hit[self.EVAL] == 0.0:
                    # Picked has E-value of 0, require candidate to have E-value < 1e-20
                    if candidate[self.EVAL] > 1e-20:
                        skip_candidate = True
                        break
                else:
                    # Require candidate E-value to be within 1e20 of picked E-value
                    if (candidate[self.EVAL] / picked_hit[self.EVAL]) > 1e20:
                        skip_candidate = True
                        break
            
            # If candidate passed all checks, add it to picked list
            if not skip_candidate:
                picked.append(candidate)
        
        return picked
    
    def process_file(self, input_file, output_file):
        """
        Process a single chromosome/strand file to remove overlaps
        
        Args:
            input_file: Path to sorted BLAST hits file
            output_file: Path to output file with overlaps removed
        """
        print(f"Processing {input_file}...")
        
        with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
            # Copy header and write to output
            header = infile.readline()
            outfile.write(header)
            
            # Process hits in clusters (overlapping hits)
            cluster = []
            last_match_end = None
            
            for line in infile:
                fields = line.strip().split('\t')
                
                # Convert numeric fields
                match_start = int(fields[10])  # chr_start
                match_end = int(fields[11])    # chr_end
                evalue = float(fields[12])     # eval
                score = float(fields[13])      # score
                
                # Filter by E-value cutoff (skip if skip_score_filtering is True)
                if not self.skip_score_filtering and evalue >= self.evalue_cutoff:
                    continue
                
                # Create hit record (with original line at the end)
                hit = fields[:14] + [line]  # Fields 0-13 + original line
                hit[self.MATCH_START] = match_start
                hit[self.MATCH_END] = match_end
                hit[self.EVAL] = evalue
                hit[self.SCORE] = score
                
                # Check if this hit overlaps with the current cluster
                if not cluster:
                    # Start first cluster
                    cluster = [hit]
                    last_match_end = match_end
                elif match_start <= last_match_end:
                    # Overlaps with current cluster, add to it
                    cluster.append(hit)
                    if match_end > last_match_end:
                        last_match_end = match_end
                else:
                    # No overlap, process existing cluster
                    picked = self._remove_only_same_query(cluster)
                    for picked_hit in picked:
                        outfile.write(picked_hit[self.ORIGINAL])
                    
                    # Start new cluster
                    cluster = [hit]
                    last_match_end = match_end
            
            # Process last cluster
            if cluster:
                picked = self._remove_only_same_query(cluster)
                for picked_hit in picked:
                    outfile.write(picked_hit[self.ORIGINAL])
        
        print(f"  Output written to {output_file}")
    
    def process_directory(self, input_dir, output_dir):
        """
        Process all chromosome/strand files in a directory
        
        Args:
            input_dir: Directory containing sorted BLAST hit files
            output_dir: Directory to write overlap-removed files
            
        Returns:
            list: Paths to output files
        """
        os.makedirs(output_dir, exist_ok=True)
        
        output_files = []
        for filename in sorted(os.listdir(input_dir)):
            if filename.endswith('_blastHits'):
                input_path = os.path.join(input_dir, filename)
                
                # Generate output filename
                output_filename = filename.replace('_blastHits', '_overlap_removed.gff')
                output_path = os.path.join(output_dir, output_filename)
                
                self.process_file(input_path, output_path)
                output_files.append(output_path)
        
        print(f"\nProcessed {len(output_files)} files")
        return output_files


def main():
    """Example usage"""
    import sys
    
    if len(sys.argv) < 3:
        print("Usage: overlap_removal.py <input_dir> <output_dir>")
        print("Example: overlap_removal.py ./blast_reorganized ./overlap_removed")
        sys.exit(1)
    
    input_dir = sys.argv[1]
    output_dir = sys.argv[2]
    
    remover = OverlapRemover()
    output_files = remover.process_directory(input_dir, output_dir)
    
    print("\nOutput files:")
    for path in output_files:
        print(f"  {path}")


if __name__ == '__main__':
    main()

