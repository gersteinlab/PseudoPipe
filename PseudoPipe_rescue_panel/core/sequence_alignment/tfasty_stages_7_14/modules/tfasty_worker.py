#!/usr/bin/env python3
"""
TFASTY Worker - Process one chunk of tfasty36 alignments

Called by SLURM job array tasks. Each task processes a subset of match_ids
defined in a manifest file, producing partial output files that are later merged.

Usage:
    python tfasty_worker.py \
        --chr 21 \
        --strand plus \
        --manifest /path/to/chunk_1.txt \
        --extended-fa /path/to/chr21.extended.fa \
        --protein-fa /path/to/proteins.fa \
        --output-dir /path/to/temp \
        --task-id 1 \
        --tfasty36-path tfasty36
"""

import argparse
import os
import sys
import pickle
from pathlib import Path

# Add modules directory to path for imports
SCRIPT_DIR = Path(__file__).parent.resolve()
sys.path.insert(0, str(SCRIPT_DIR))

from fasta_align import FastaAligner


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description='Process a chunk of tfasty36 alignments',
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    
    parser.add_argument('--chr', required=True,
                        help='Chromosome ID (e.g., 21, X)')
    parser.add_argument('--strand', required=True, choices=['plus', 'minus'],
                        help='Strand (plus or minus)')
    parser.add_argument('--manifest', required=True,
                        help='Path to manifest file listing match_ids for this chunk')
    parser.add_argument('--extended-fa', required=True,
                        help='Path to extended FASTA file (genomic sequences)')
    parser.add_argument('--protein-fa', required=True,
                        help='Path to protein FASTA file')
    parser.add_argument('--output-dir', required=True,
                        help='Directory for output files')
    parser.add_argument('--task-id', type=int, required=True,
                        help='Task ID (1-based, from SLURM_ARRAY_TASK_ID)')
    parser.add_argument('--tfasty36-path', default='tfasty36',
                        help='Path to tfasty36 executable (default: tfasty36)')
    
    return parser.parse_args()


def load_manifest(manifest_path: str) -> list:
    """Load list of match_ids from manifest file."""
    with open(manifest_path, 'r') as f:
        return [line.strip() for line in f if line.strip()]


def main():
    """Main worker function."""
    args = parse_args()
    
    # Create output directory
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Output files for this task (with task_id suffix)
    output_log = output_dir / f"chr{args.chr}.fasta.align.{args.task_id}.log"
    output_pickle = output_dir / f"chr{args.chr}_fx2seqId.{args.task_id}.p"
    
    print(f"[Task {args.task_id}] Processing chr{args.chr} ({args.strand})")
    print(f"  Manifest: {args.manifest}")
    print(f"  Output log: {output_log}")
    print(f"  Output pickle: {output_pickle}")
    
    # Load manifest (list of match_ids for this task)
    match_ids = load_manifest(args.manifest)
    if not match_ids:
        print(f"[Task {args.task_id}] No match_ids in manifest, skipping")
        # Write empty outputs
        output_log.touch()
        with open(output_pickle, 'wb') as f:
            pickle.dump({}, f)
        return
    
    print(f"[Task {args.task_id}] Processing {len(match_ids)} sequences")
    
    # Initialize aligner
    aligner = FastaAligner(tfasty36_path=args.tfasty36_path)
    
    # Load protein and extended sequence dictionaries
    print(f"[Task {args.task_id}] Loading protein sequences...")
    protein_dict = aligner.load_protein_fasta(args.protein_fa)
    
    print(f"[Task {args.task_id}] Loading extended sequences...")
    extended_dict = aligner.load_extended_fasta(args.extended_fa)
    
    # seq_id offset: Use task_id * 100000 to avoid collisions when merging
    # This allows up to 100,000 sequences per task (well above typical chunk sizes)
    seq_counter = (args.task_id - 1) * 100000
    fx2seqId = {}
    
    alignment_count = 0
    failed_count = 0
    missing_proteins = set()
    missing_sequences = set()
    
    # Process match_ids in this chunk
    with open(output_log, 'w') as log_f:
        for match_id in match_ids:
            # Check if match_id exists in extended sequences
            if match_id not in extended_dict:
                missing_sequences.add(match_id)
                continue
            
            header, dna_seq = extended_dict[match_id]
            
            # Extract query protein ID from match_id (format: ENSP...===chr===pos)
            query_id = match_id.split('===')[0]
            
            # Get protein sequence (try with version, then without)
            prot_seq = protein_dict.get(query_id)
            if not prot_seq:
                # Try without version (ENSP00000123456.1 → ENSP00000123456)
                query_id_base = query_id.split('.')[0] if '.' in query_id else query_id
                prot_seq = protein_dict.get(query_id_base)
                if prot_seq:
                    query_id = query_id_base
            
            if not prot_seq:
                missing_proteins.add(query_id)
                continue
            
            # Create short ID for this alignment
            short_id = f'seq_{seq_counter}'
            fx2seqId[short_id] = match_id
            seq_counter += 1
            
            # Run tfasty36 alignment
            alignment_output = aligner.run_tfasty36_alignment(
                prot_seq, dna_seq, query_id, short_id
            )
            
            if alignment_output:
                log_f.write(alignment_output)
                alignment_count += 1
            else:
                failed_count += 1
    
    # Save partial fx2seqId mapping
    with open(output_pickle, 'wb') as f:
        pickle.dump(fx2seqId, f, protocol=pickle.HIGHEST_PROTOCOL)
    
    # Report summary
    print(f"[Task {args.task_id}] Complete:")
    print(f"  Successful alignments: {alignment_count}")
    if failed_count > 0:
        print(f"  Failed alignments: {failed_count}")
    if missing_proteins:
        print(f"  Missing proteins: {len(missing_proteins)}")
    if missing_sequences:
        print(f"  Missing sequences in extended FASTA: {len(missing_sequences)}")
    print(f"  Output: {output_log}")
    print(f"  Mapping: {output_pickle}")


if __name__ == '__main__':
    main()

