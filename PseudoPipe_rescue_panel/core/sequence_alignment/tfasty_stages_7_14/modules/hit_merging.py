#!/usr/bin/env python
"""
Hit Merging Module - Adapted from PseudoPipe's mergeMatchesSameQuery.py

Merges adjacent BLAST hits from the same query protein into multi-exon pseudogenes.
Groups hits into putative pseudogenes based on chromosomal distance and query coverage.

Input: Overlap-removed BLAST hits per chromosome/strand
Output: Merged pseudogene candidates with exon structure
"""

import os


class HitMerger:
    """Merge adjacent BLAST hits into multi-exon pseudogenes"""
    
    # Field indices
    (QUERY, CHR_ID, IDENT, OVERLAP, POSITIVES, GAPS, STRAND,
     QUERY_START, QUERY_END, QUERY_LEN, CHROM_START, CHROM_END,
     EXPECT, SCORE, MATCH_ID_BUG, KEY_TAG) = range(16)
    
    def __init__(self, query_gap_cutoff=60, chrom_distance_cutoff=100000):
        """
        Initialize hit merger
        
        Args:
            query_gap_cutoff: Maximum nucleotide gap for merging adjacent hits (default: 60, from PseudoPipe)
            chrom_distance_cutoff: Maximum chromosomal distance for same pseudogene (default: 100000, from PseudoPipe)
        """
        self.query_gap_cutoff = query_gap_cutoff
        self.chrom_distance_cutoff = chrom_distance_cutoff
    
    @staticmethod
    def _check_if_same_gene(prev_start, prev_end, start, end, strand, query_len):
        """
        Check if two successive hits could be exons of the same pseudogene
        
        Criteria (from PseudoPipe):
        1. Previous ROS overlaps and is nearly co-terminal with current ROS (overlap <= 20 aa or 20% of query)
        2. Current ROS extends beyond previous ROS (overlap <= 20 aa or 20% of query)
        3. No overlap at all (adjacent exons)
        
        Args:
            prev_start, prev_end: Query coordinates of previous hit
            start, end: Query coordinates of current hit
            strand: Strand (+/-)
            query_len: Total query protein length
            
        Returns:
            bool: True if hits could belong to same pseudogene
        """
        overlap_limit = 20
        if query_len > 100:
            overlap_limit = 0.20 * query_len
        
        if strand == '+':
            # Case 1: Current is contained within previous, ends near previous end
            if (start >= prev_start and
                end >= prev_end - 2 and
                end <= prev_end and
                (end - start + 1) <= overlap_limit):
                return True
            
            # Case 2: Current extends beyond previous, small overlap
            if (start >= prev_start and
                start <= prev_end and
                end >= prev_end and
                (prev_end - start + 1) <= overlap_limit):
                return True
            
            # Case 3: No overlap (adjacent)
            if start >= prev_end:
                return True
        else:  # Minus strand
            # Case 1: Current is contained within previous, starts near previous start
            if (prev_end >= end and
                start >= prev_start and
                start <= prev_start + 2 and
                (end - start + 1) <= overlap_limit):
                return True
            
            # Case 2: Current extends before previous, small overlap
            if (prev_end >= end and
                end >= prev_start and
                start <= prev_start and
                (end - prev_start + 1) <= overlap_limit):
                return True
            
            # Case 3: No overlap (adjacent)
            if end <= prev_start:
                return True
        
        return False
    
    @staticmethod
    def _print_score(score):
        """Format score for output (PseudoPipe compatibility)"""
        s = '%.2f' % score
        if len(s) > 5:
            s = s[:5] + s[5:].rstrip('0').rstrip('.')
        return s
    
    def process_file(self, input_file, output_merged, output_collapsed, chromosome):
        """
        Process a single chromosome/strand file to merge hits
        
        Args:
            input_file: Path to overlap-removed file
            output_merged: Path to output merged file (per-exon output)
            output_collapsed: Path to output collapsed file (per-pseudogene output)
            chromosome: Chromosome name (for output formatting)
        """
        print(f"Processing {input_file}...")
        
        # Read all hits and group by query
        gff_hash = {}
        with open(input_file, 'r') as infile:
            for line in infile:
                if line.startswith('#'):
                    continue
                
                fields = line.strip().split('\t')
                if len(fields) < 14:
                    continue
                
                # Add fields for MATCH_ID_BUG and KEY_TAG
                fields += [-1, '']
                
                # Convert numeric fields
                for idx in [self.CHROM_START, self.CHROM_END, self.QUERY_START,
                            self.QUERY_END, self.QUERY_LEN]:
                    fields[idx] = int(fields[idx])
                
                query = fields[self.QUERY]
                if query not in gff_hash:
                    gff_hash[query] = []
                gff_hash[query].append(fields)
        
        if not gff_hash:
            print(f"  No hits found in {input_file}")
            return
        
        # Process each query's hits
        with open(output_merged, 'w') as out1, open(output_collapsed, 'w') as out2:
            # Write headers
            out1.write('\t'.join(['#chr', 'merged', 'merged', 'chrom_start', 'chrom_end', 'strand',
                                  'query', 'match_id', 'exonRank', 'num_of_exons', 'unique_name',
                                  'query_start', 'query_end', 'query_len', 'expect', 'score']) + '\n')
            
            out2.write('\t'.join(['#chr', 'merged', 'collapsed', 'chrom_start', 'chrom_end', 'strand',
                                  'query', 'gene_id', 'num_of_exons', 'unique_name', 'query_start',
                                  'query_end', 'query_len', 'frac', 'expect', 'score', 'exon_bound']) + '\n')
            
            for query in sorted(gff_hash.keys()):
                matches = gff_hash[query]
                # Sort by chromosome start position
                matches.sort(key=lambda x: x[self.CHROM_START])
                
                # Initialize with first match
                curr_exon = matches.pop(0)
                c_q_start, c_q_end = curr_exon[self.QUERY_START], curr_exon[self.QUERY_END]
                
                # gene_list: list of pseudogenes, each containing list of exons
                gene_list = [[]]
                
                for new_exon in matches:
                    distance_on_chrom = new_exon[self.CHROM_START] - curr_exon[self.CHROM_END] - 1
                    n_q_start, n_q_end = new_exon[self.QUERY_START], new_exon[self.QUERY_END]
                    
                    # Case 0: Different strand or too far apart -> start new pseudogene
                    if (new_exon[self.STRAND] != curr_exon[self.STRAND] or
                        distance_on_chrom > self.chrom_distance_cutoff):
                        curr_exon[self.MATCH_ID_BUG] = 0
                        gene_list[-1].append(curr_exon)
                        gene_list.append([])  # Start new pseudogene
                        curr_exon = new_exon
                        c_q_start, c_q_end = curr_exon[self.QUERY_START], curr_exon[self.QUERY_END]
                        continue
                    
                    # Check if hits could be part of same pseudogene
                    is_same_gene = self._check_if_same_gene(
                        c_q_start, c_q_end, n_q_start, n_q_end,
                        new_exon[self.STRAND], new_exon[self.QUERY_LEN]
                    )
                    
                    if not is_same_gene:
                        # Case 1: Different pseudogene (query overlap too large)
                        curr_exon[self.MATCH_ID_BUG] = 0
                        gene_list[-1].append(curr_exon)
                        gene_list.append([])  # Start new pseudogene
                        curr_exon = new_exon
                        c_q_start, c_q_end = curr_exon[self.QUERY_START], curr_exon[self.QUERY_END]
                        continue
                    
                    # Same pseudogene: Case 2 (merge) or Case 3 (new exon)
                    
                    # Calculate query gap (accounting for missing amino acids)
                    if new_exon[self.STRAND] == '+':
                        query_overlap = n_q_start - c_q_end - 1
                    else:
                        query_overlap = c_q_start - n_q_end - 1
                    
                    if query_overlap < 0:
                        query_overlap = 0
                    query_gap_nt = 3 * query_overlap
                    
                    # Case 2: Merge if chromosomal distance is small (considering query gap)
                    if distance_on_chrom - query_gap_nt <= self.query_gap_cutoff:
                        # Merge new exon into current exon
                        curr_exon[self.CHROM_END] = new_exon[self.CHROM_END]
                        if n_q_start <= c_q_start:
                            c_q_start = curr_exon[self.QUERY_START] = n_q_start
                        if n_q_end >= c_q_end:
                            c_q_end = curr_exon[self.QUERY_END] = n_q_end
                        if float(new_exon[self.EXPECT]) < float(curr_exon[self.EXPECT]):
                            curr_exon[self.EXPECT] = new_exon[self.EXPECT]
                    else:
                        # Case 3: New exon of current pseudogene
                        curr_exon[self.MATCH_ID_BUG] = 1  # Flag for multi-exon pseudogene
                        gene_list[-1].append(curr_exon)
                        
                        curr_exon = new_exon
                        if c_q_start > curr_exon[self.QUERY_START]:
                            c_q_start = curr_exon[self.QUERY_START]
                        if c_q_end < curr_exon[self.QUERY_END]:
                            c_q_end = curr_exon[self.QUERY_END]
                
                # Don't forget last exon
                curr_exon[self.MATCH_ID_BUG] = 0
                gene_list[-1].append(curr_exon)
                
                # Generate output for each pseudogene
                for g_idx, exons in enumerate(gene_list):
                    num_exons = len(exons)
                    
                    # Write per-exon output (merged file)
                    for e_idx, exon in enumerate(exons):
                        match_id = f"{exon[self.QUERY]}==={g_idx + 1}"
                        if exon[self.MATCH_ID_BUG] or e_idx > 0:
                            match_id += f"==={e_idx + 1}"
                        
                        key_tag = f"{exon[self.QUERY]}==={chromosome}==={exon[self.CHROM_START]}"
                        exon[self.KEY_TAG] = key_tag
                        
                        out1.write('\t'.join([
                            exon[self.CHR_ID], 'merged', 'merged',
                            str(exon[self.CHROM_START]), str(exon[self.CHROM_END]),
                            exon[self.STRAND], exon[self.QUERY], match_id,
                            str(e_idx + 1), str(num_exons), key_tag,
                            str(exon[self.QUERY_START]), str(exon[self.QUERY_END]),
                            str(exon[self.QUERY_LEN]), exon[self.EXPECT],
                            str(exon[self.SCORE])
                        ]) + '\n')
                    
                    # Write per-pseudogene output (collapsed file)
                    first_exon = exons[0]
                    last_c_start, last_c_end = first_exon[self.CHROM_START], first_exon[self.CHROM_END]
                    last_q_start, last_q_end = first_exon[self.QUERY_START], first_exon[self.QUERY_END]
                    last_expect = first_exon[self.EXPECT]
                    last_score = float(first_exon[self.SCORE])
                    exon_bound = f"{last_c_start}..{last_c_end}"
                    
                    for exon in exons[1:]:
                        c_start, c_end = exon[self.CHROM_START], exon[self.CHROM_END]
                        q_start, q_end = exon[self.QUERY_START], exon[self.QUERY_END]
                        
                        if c_start < last_c_start:
                            last_c_start = c_start
                        if c_end > last_c_end:
                            last_c_end = c_end
                        if q_start < last_q_start:
                            last_q_start = q_start
                        if q_end > last_q_end:
                            last_q_end = q_end
                        if float(exon[self.EXPECT]) < float(last_expect):
                            last_expect = exon[self.EXPECT]
                        last_score += float(exon[self.SCORE])
                        
                        exon_bound += f" {c_start}..{c_end}"
                    
                    frac = float(last_q_end - last_q_start + 1) / first_exon[self.QUERY_LEN]
                    
                    out2.write('\t'.join([
                        first_exon[self.CHR_ID], 'merged', 'merged',
                        str(last_c_start), str(last_c_end), first_exon[self.STRAND],
                        first_exon[self.QUERY],
                        f"{first_exon[self.QUERY]}==={g_idx + 1}",
                        str(num_exons), first_exon[self.KEY_TAG],
                        str(last_q_start), str(last_q_end), str(first_exon[self.QUERY_LEN]),
                        f"{frac:.2f}", last_expect, self._print_score(last_score),
                        exon_bound
                    ]) + '\n')
        
        print(f"  Merged output: {output_merged}")
        print(f"  Collapsed output: {output_collapsed}")
    
    def process_directory(self, input_dir, output_dir):
        """
        Process all chromosome/strand files in a directory
        
        Args:
            input_dir: Directory containing overlap-removed files
            output_dir: Directory to write merged files
            
        Returns:
            tuple: (merged_files, collapsed_files)
        """
        os.makedirs(output_dir, exist_ok=True)
        
        merged_files = []
        collapsed_files = []
        
        for filename in sorted(os.listdir(input_dir)):
            if '_overlap_removed.gff' in filename:
                input_path = os.path.join(input_dir, filename)
                
                # Extract chromosome name
                chrom = filename.split('_')[0]
                
                # Generate output filenames
                base = filename.replace('_overlap_removed.gff', '')
                merged_path = os.path.join(output_dir, f"{base}_merged.gff")
                collapsed_path = os.path.join(output_dir, f"{base}_collapsed.gff")
                
                self.process_file(input_path, merged_path, collapsed_path, chrom)
                merged_files.append(merged_path)
                collapsed_files.append(collapsed_path)
        
        print(f"\nProcessed {len(merged_files)} files")
        return merged_files, collapsed_files


def main():
    """Example usage"""
    import sys
    
    if len(sys.argv) < 3:
        print("Usage: hit_merging.py <input_dir> <output_dir>")
        print("Example: hit_merging.py ./overlap_removed ./merged")
        sys.exit(1)
    
    input_dir = sys.argv[1]
    output_dir = sys.argv[2]
    
    merger = HitMerger()
    merged_files, collapsed_files = merger.process_directory(input_dir, output_dir)
    
    print("\nMerged output files:")
    for path in merged_files:
        print(f"  {path}")
    
    print("\nCollapsed output files:")
    for path in collapsed_files:
        print(f"  {path}")


if __name__ == '__main__':
    main()

