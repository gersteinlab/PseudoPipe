#!/usr/bin/env python
"""
Parse FASTA Alignment Module (Stage 10)

Parses tfasty36 alignment logs and produces .fasta.raw.{gff,fa} outputs.

Adapted from PseudoPipe's parseFastaAlignment.py
"""

import os
import pickle
import re
from pathlib import Path
from typing import Dict, List, Tuple, Optional


class FastaAlignmentParser:
    """Parse tfasty36 alignment logs and update GFF records"""
    
    def __init__(self):
        """Initialize parser"""
        pass
    
    def load_fx2seqid_mapping(self, pickle_file: Path) -> Dict[str, str]:
        """
        Load the fx2seqId mapping (seq_N → full match_id)
        
        Args:
            pickle_file: Path to chr*_fx2seqId.p file
            
        Returns:
            Dictionary mapping short IDs to full IDs
        """
        with open(pickle_file, 'rb') as f:
            return pickle.load(f)
    
    def parse_tfasty_output(self, tfasty_block: str) -> Optional[Dict]:
        """
        Parse a single >>seq_X block from tfasty36 output
        
        Block format (lines 249-280 in log):
          >>seq_0
          ; tfy_frame: f
          ; sw_score: 182
          ; sw_ident: 0.500
          >ENSP00000499 ..
          ; sq_len: 189
          ; al_start: 6
          ; al_stop: 69
          FPTSRGCCFRNGGSESLFRQCRRRLIPHPRRLWPFVRRRTQVPQDSPGQA...
          >seq_0 ..
          ; sq_len: 686
          ; al_start: 248
          ; al_stop: 427
          FPS---CCLRKAQSESLF*QYTYWLSLHP*YHWPFDKRHPQVTQFSPGQV...
          ; al_cons:
          ::.---::.:.. ::::: :    :  ::   ::: .:. :: : ::::.
        
        Args:
            tfasty_block: Single >>seq_X block string
            
        Returns:
            Dictionary with alignment details, or None if parsing fails
        """
        results = {}
        
        # Extract frame (forward/reverse)
        frame_match = re.search(r'; tfy_frame:\s*([fr])', tfasty_block)
        if frame_match:
            results['strand'] = '+' if frame_match.group(1) == 'f' else '-'
        
        # Extract scores (sw_score, not sy_score for tfasty36)
        score_match = re.search(r'; sw_score:\s*(\d+)', tfasty_block)
        if score_match:
            results['score'] = int(score_match.group(1))
        
        # Extract identity (as fraction, e.g., 0.500 = 50%)
        ident_match = re.search(r'; sw_ident:\s*([\d.]+)', tfasty_block)
        if ident_match:
            results['identity'] = float(ident_match.group(1))
        
        # Extract expect value
        expect_match = re.search(r'; tfy_expect:\s*([\d.e+-]+)', tfasty_block)
        if expect_match:
            results['expect'] = expect_match.group(1)
        
        # Split block into query and target sections
        # Query section: >ENSP... to >seq_X
        # Target section: >seq_X to ; al_cons:
        
        # Extract query protein sequence and coordinates
        query_section = re.search(r'>(ENSP\d+).*?\.\.\n(.*?)(?=\n>seq_)', tfasty_block, re.DOTALL)
        if query_section:
            query_data = query_section.group(2)
            # Extract sq_len, al_start, al_stop
            query_len_match = re.search(r'; sq_len:\s*(\d+)', query_data)
            if query_len_match:
                results['query_len'] = query_len_match.group(1)
            
            query_coords = re.search(r'; al_start:\s*(\d+).*?; al_stop:\s*(\d+)', query_data, re.DOTALL)
            if query_coords:
                results['query_start'] = query_coords.group(1)
                results['query_stop'] = query_coords.group(2)
            
            # Extract query sequence (everything after al_display_start until newline>)
            query_seq_match = re.search(r'; al_display_start:.*?\n(.*?)(?=\n>|$)', query_data, re.DOTALL)
            if query_seq_match:
                query_seq_raw = query_seq_match.group(1)
                # Remove whitespace and line numbers
                query_seq = re.sub(r'\s+', '', query_seq_raw)
                results['query_seq'] = [c + '\n' for c in query_seq if c in 'ACDEFGHIKLMNPQRSTVWY-']
        
        # Extract target (seq_X) sequence and coordinates
        # Need to find AFTER the query section ends (look for the SECOND >seq_ that has ; sq_len AFTER it)
        # Split at query section end, then find target in remainder
        parts = re.split(r'(>(ENSP\d+).*?\.\.\n.*?(?=\n>seq_))', tfasty_block, maxsplit=1, flags=re.DOTALL)
        target_block = parts[-1] if len(parts) > 1 else tfasty_block
        target_section = re.search(r'>seq_\d+.*?\.\.\n(.*?)(?=; al_cons:|$)', target_block, re.DOTALL)
        if target_section:
            target_data = target_section.group(1)
            # Extract al_start, al_stop (these are DNA coordinates in extended region)
            target_coords = re.search(r'; al_start:\s*(\d+).*?; al_stop:\s*(\d+)', target_data, re.DOTALL)
            if target_coords:
                results['target_start'] = int(target_coords.group(1))
                results['target_stop'] = int(target_coords.group(2))
            
            # Extract target sequence (with stops/frameshifts)
            target_seq_match = re.search(r'; al_display_start:.*?\n(.*?)(?=; al_cons:|$)', target_data, re.DOTALL)
            if target_seq_match:
                target_seq_raw = target_seq_match.group(1)
                # Remove whitespace and line numbers, keep stops (*), frameshifts (/, \)
                target_seq = re.sub(r'\s+', '', target_seq_raw)
                results['match_seq'] = [c + '\n' for c in target_seq if c in 'ACDEFGHIKLMNPQRSTVWY-*Xx/\\']
        
        return results if results else None
    
    def parse_alignment_log(self, log_file: Path, fx2seqid: Dict[str, str]) -> Dict[str, Dict]:
        """
        Parse the entire .fasta.align.log file (tfasty36 format)
        
        Log structure:
          - Multiple protein queries concatenated
          - Each protein query contains multiple >>seq_X blocks (forward/reverse frames)
          - We extract BEST hit (forward frame, highest score) per seq_X
        
        Args:
            log_file: Path to chr*.fasta.align.log
            fx2seqid: Mapping of short IDs to full IDs
            
        Returns:
            Dictionary: {match_id: alignment_data}
        """
        with open(log_file, 'r') as f:
            log_content = f.read()
        
        # Split by >>seq_X blocks (not >>> protein headers)
        # Pattern: >>seq_X followed by alignment data until next >> or >>>
        seq_blocks = re.split(r'\n(?=>>seq_\d+)', log_content)
        
        alignments = {}
        for block in seq_blocks:
            if not block.strip() or not block.startswith('>>seq_'):
                continue
            
            # Extract seq_X ID from block start
            # Format: ">>seq_0" at start of line
            match_id_match = re.match(r'>>(seq_\d+)', block)
            if not match_id_match:
                continue
            
            short_id = match_id_match.group(1)
            
            # Map to full ID
            if short_id not in fx2seqid:
                print(f"    Warning: {short_id} not found in fx2seqId mapping")
                continue
            
            full_id = fx2seqid[short_id]
            
            # Skip if we already have this (keep first/best hit only)
            if full_id in alignments:
                continue
            
            # Parse this seq_X block
            alignment_data = self.parse_tfasty_output(block)
            if alignment_data:
                alignments[full_id] = alignment_data
        
        return alignments
    
    def remove_redundant_matches(self, gff_hash: Dict, sorted_keys: List[str]) -> List[str]:
        """
        Remove redundant/overlapping matches (PseudoPipe logic)
        
        Args:
            gff_hash: Dictionary of GFF records
            sorted_keys: List of keys sorted by chr_start, then chr_end (reversed)
            
        Returns:
            List of keys to keep (non-redundant)
        """
        if not sorted_keys:
            return []
        
        prev_key = sorted_keys[0]
        kept_matches = []
        
        for i in range(1, len(sorted_keys)):
            curr_key = sorted_keys[i]
            curr = gff_hash[curr_key]
            prev = gff_hash[prev_key]
            
            # Check if aligned (if not aligned, skip this match)
            if not curr.get('aligned', False):
                continue
            if not prev.get('aligned', False):
                kept_matches.append(prev_key)
                prev_key = curr_key
                continue
            
            # Different strand, query, or non-overlapping → keep both
            if (curr['strand'] != prev['strand'] or 
                curr['query'] != prev['query'] or 
                curr['chr_start'] > prev['chr_end']):
                kept_matches.append(prev_key)
                prev_key = curr_key
            
            # Current contains previous
            elif (curr['query'] == prev['query'] and 
                  curr['chr_start'] == prev['chr_start'] and 
                  curr['chr_end'] > prev['chr_end']):
                print(f"  {curr_key} contains {prev_key}, ignoring {prev_key}")
                # Don't add prev, move to curr
                prev_key = curr_key
            
            # Previous contains current
            elif (curr['query'] == prev['query'] and 
                  curr['chr_start'] >= prev['chr_start'] and 
                  curr['chr_end'] <= prev['chr_end']):
                print(f"  {prev_key} contains {curr_key}, ignoring {curr_key}")
                # Don't change prev_key (keep prev, skip curr)
            
            # Overlapping
            elif (curr['query'] == prev['query'] and 
                  curr['chr_start'] <= prev['chr_end']):
                print(f"  {curr_key} overlaps {prev_key}, keeping both")
                kept_matches.append(prev_key)
                prev_key = curr_key
            
            else:
                # Fallback: keep prev, move to curr
                kept_matches.append(prev_key)
                prev_key = curr_key
        
        # Add the last one
        if prev_key not in kept_matches and gff_hash[prev_key].get('aligned', False):
            kept_matches.append(prev_key)
        
        return kept_matches
    
    def process_file(self, extended_gff: Path, align_log: Path, fx2seqid_pickle: Path,
                     output_gff: Path, output_fa: Path, chr_name: str):
        """
        Process a single chromosome's alignment data
        
        Args:
            extended_gff: Input GFF from Stage 6 (extended matches)
            align_log: Input log from Stage 7-9 (tfasty36 output)
            fx2seqid_pickle: Pickle file mapping short IDs to full IDs
            output_gff: Output GFF path (step_3/*.fasta.raw.gff)
            output_fa: Output FASTA path (step_3/*.fasta.raw.fa)
            chr_name: Chromosome name (e.g., '21')
        """
        print(f"  Processing chromosome {chr_name}...")
        
        # Load fx2seqId mapping
        fx2seqid = self.load_fx2seqid_mapping(fx2seqid_pickle)
        print(f"    Loaded {len(fx2seqid)} ID mappings")
        
        # Load extended GFF
        gff_hash = {}
        with open(extended_gff, 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('#') or not line:
                    continue
                
                fields = line.split('\t')
                if len(fields) < 11:
                    continue
                
                # Parse GFF fields (matches PseudoPipe format from Stage 6)
                unique_name = fields[10]  # unique_name is field 10
                gff_hash[unique_name] = {
                    'f1': fields[0],
                    'f2': fields[1],
                    'f3': fields[2],
                    'chr_start': int(fields[3]),
                    'chr_end': int(fields[4]),
                    'strand': fields[5],
                    'query': fields[6],
                    'match_id': fields[7],
                    'exon_rank': fields[8],
                    'num_exons': fields[9],
                    'unique_name': unique_name,
                    'query_start': fields[11] if len(fields) > 11 else '',
                    'query_end': fields[12] if len(fields) > 12 else '',
                    'query_len': fields[13] if len(fields) > 13 else '',
                    'expect': fields[14] if len(fields) > 14 else '',
                    'score': '',
                    'ident': '',
                    'query_seq': [],
                    'match_seq': [],
                    'chr': chr_name,
                    'aligned': False  # Track if alignment succeeded
                }
        
        print(f"    Loaded {len(gff_hash)} extended matches from GFF")
        
        # Parse alignment log
        alignments = self.parse_alignment_log(align_log, fx2seqid)
        print(f"    Parsed {len(alignments)} alignments from log")
        
        # Update GFF with alignment data
        for match_id, align_data in alignments.items():
            if match_id not in gff_hash:
                print(f"    Warning: {match_id} from alignment not found in GFF")
                continue
            
            gff = gff_hash[match_id]
            
            # Update coordinates (adjust based on alignment within extended region)
            # PseudoPipe's coordinate adjustment logic
            if 'target_start' in align_data and 'target_stop' in align_data:
                t_start = align_data['target_start']
                t_stop = align_data['target_stop']
                strand = align_data.get('strand', gff['strand'])
                
                # Save original start before modification
                orig_start = gff['chr_start']
                
                if strand == '+':
                    gff['chr_start'] = orig_start + t_start - 1
                    gff['chr_end'] = orig_start + t_stop - 1
                else:
                    gff['chr_start'] = orig_start + t_stop - 1
                    gff['chr_end'] = orig_start + t_start - 1
                
                gff['strand'] = strand
            
            # Update query info
            if 'query_start' in align_data:
                gff['query_start'] = align_data['query_start']
            if 'query_stop' in align_data:
                gff['query_end'] = align_data['query_stop']
            if 'query_len' in align_data:
                gff['query_len'] = align_data['query_len']
            
            # Update scores
            if 'score' in align_data:
                gff['score'] = str(align_data['score'])
            if 'identity' in align_data:
                gff['ident'] = str(align_data['identity'])
            if 'expect' in align_data:
                gff['expect'] = align_data['expect']
            
            # Update sequences
            if 'query_seq' in align_data:
                gff['query_seq'] = align_data['query_seq']
            if 'match_seq' in align_data:
                gff['match_seq'] = align_data['match_seq']
            
            # Update query protein ID (extract base ENSP ID from match_id)
            # match_id format: ENSP00000123456.1===21===5544441
            if '===' in match_id:
                query_protein = match_id.split('===')[0]  # Extract ENSP00000123456.1
                gff['query'] = query_protein
            
            # Mark as successfully aligned
            gff['aligned'] = True
        
        # Sort matches (by chr_start, then by chr_end reversed)
        gff_keys = list(gff_hash.keys())
        gff_keys.sort(key=lambda k: gff_hash[k]['chr_end'], reverse=True)
        gff_keys.sort(key=lambda k: gff_hash[k]['chr_start'])
        
        print(f"    Sorted {len(gff_keys)} matches")
        
        # Remove redundant matches
        kept_keys = self.remove_redundant_matches(gff_hash, gff_keys)
        print(f"    Kept {len(kept_keys)} non-redundant matches")
        
        # Write output files
        output_gff.parent.mkdir(parents=True, exist_ok=True)
        output_fa.parent.mkdir(parents=True, exist_ok=True)
        
        with open(output_gff, 'w') as gff_out, open(output_fa, 'w') as fa_out:
            # Write GFF header
            gff_out.write('\t'.join(['#chr', 'extd', 'alned', 'chrom_start', 'chrom_end', 'strand', 
                                      'query', 'match_id', 'exonRank', 'num_of_exons', 'unique_name', 
                                      'query_start', 'query_end', 'query_len', 'expect', 'score', 'ident']) + '\n')
            
            # Write kept matches
            for key in kept_keys:
                gff = gff_hash[key]
                
                # Write GFF line
                gff_out.write('\t'.join([
                    gff['chr'], 'extd', 'alned',
                    str(gff['chr_start']), str(gff['chr_end']), gff['strand'],
                    gff['query'], gff['match_id'], gff['exon_rank'], gff['num_exons'], key,
                    gff['query_start'], gff['query_end'], gff['query_len'], gff['expect'], 
                    gff['score'], gff['ident']
                ]) + '\n')
                
                # Write FASTA entry
                fa_out.write(' '.join([
                    '>' + key, gff['chr'], gff['strand'],
                    str(gff['chr_start']), str(gff['chr_end']),
                    gff['query'], gff['match_id'],
                    gff['query_start'], gff['query_end'], gff['query_len'],
                    gff['expect'], gff['score']
                ]) + '\n')
                
                # Write sequences (query on line 1, match on line 2)
                fa_out.write(''.join([s[:-1] for s in gff['query_seq']]) + '\n')
                fa_out.write(''.join([s[:-1] for s in gff['match_seq']]) + '\n')
        
        print(f"  ✓ Created {output_gff.name}")
        print(f"  ✓ Created {output_fa.name}")
        
        return len(kept_keys)


def main():
    """Test the parser"""
    import sys
    
    if len(sys.argv) < 6:
        print("Usage: parse_fasta_alignment.py <extended_gff> <align_log> <fx2seqid_pickle> <output_gff> <output_fa> <chr_name>")
        sys.exit(1)
    
    parser = FastaAlignmentParser()
    parser.process_file(
        Path(sys.argv[1]),  # extended GFF
        Path(sys.argv[2]),  # align log
        Path(sys.argv[3]),  # pickle
        Path(sys.argv[4]),  # output GFF
        Path(sys.argv[5]),  # output FA
        sys.argv[6]  # chr name
    )


if __name__ == '__main__':
    main()
