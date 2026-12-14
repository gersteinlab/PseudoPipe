#!/usr/bin/env python3
"""Seed search: find every region of a chromosome that resembles a known protein.

Runs an MMseqs2 translated search (protein queries against the six-frame translation of a
soft-masked chromosome, iterated profile search at maximum sensitivity) and writes the hits as
a tab-separated table. These hits seed the pseudogene pipeline that follows.

Usage:
    seed_search.py --protein PEP.fa --genome CHR.fa --output DIR [--chr N] [--threads 8]
                   [--sensitivity 7.5] [--iterations 3] [--evalue 0.1] [--min-orf-length 15]

Arguments:
    --protein         protein FASTA, the queries
    --genome          genome or chromosome FASTA, the target (may be soft-masked)
    --output          output directory (created if missing)
    --chr             chromosome name; names the hit table chr<N>.mmseqs2.hits.tsv
                      (without it the table is all.mmseqs2.hits.tsv)
    --threads         CPU threads for every mmseqs step (default 8)
    --sensitivity     mmseqs -s, 1 to 7.5 (default 7.5, the most sensitive)
    --iterations      profile-search iterations, mmseqs --num-iterations (default 3)
    --evalue          E-value threshold, mmseqs -e (default 0.1)
    --min-orf-length  shortest translated ORF searched, in amino acids, mmseqs --min-length (default 15)

Inputs:  the two FASTA files and `mmseqs` on PATH.
Outputs: <output>/mmseqs2_db/{proteinDB,genomeDB,resultDB,tmp}, the MMseqs2 databases (an existing
         proteinDB or genomeDB is reused; resultDB is removed and rebuilt on every run);
         <output>/chr<N>.mmseqs2.hits.tsv, one hit per line, no header, 14 tab-separated columns:
         query target pident alnlen mismatch gapopen qstart qend tstart tend evalue bits qlen tlen.
Stdout:  the mmseqs version, each mmseqs command line with the first 20 lines of its own output
         (parameter dump and timings), and the final hit count.
Exit status 1 when an input file or mmseqs is missing; a failing mmseqs command raises RuntimeError.
"""
import argparse
import os
import subprocess
import sys
from pathlib import Path

HIT_COLUMNS = 'query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen'


def run_mmseqs(cmd, description):
    """Echo and run one mmseqs command, then print the first 20 lines of its output; raise RuntimeError when it fails."""
    print(f"\nRunning: {description}")
    print(f"Command: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"STDERR: {result.stderr}")
        raise RuntimeError(f"Command failed: {' '.join(cmd)}")
    if result.stdout:
        lines = result.stdout.strip().split('\n')
        for line in lines[:20]:
            print(line)
        if len(lines) > 20:
            print(f"... ({len(lines) - 20} more lines)")


def report_mmseqs_version():
    """Print the mmseqs version, or exit 1 when mmseqs is not installed."""
    try:
        result = subprocess.run(['mmseqs', 'version'], capture_output=True, text=True)
    except FileNotFoundError:
        print("ERROR: MMseqs2 not found. Please install it first:")
        print("  conda install -c conda-forge -c bioconda mmseqs2")
        sys.exit(1)
    print(f"MMseqs2 version: {result.stdout.strip()}")


def create_db(fasta, db, kind):
    """Build the MMseqs2 database `db` from `fasta` unless it exists; `kind` is 'protein' or 'genome'."""
    if db.exists():
        print(f"{kind.capitalize()} database exists: {db}")
        return
    # Path() normalises the FASTA path ('./x', 'a//b') as it appears on the command line
    run_mmseqs(['mmseqs', 'createdb', str(Path(fasta)), str(db)], f"Creating {kind} database")


def translated_search(protein_db, genome_db, result_db, tmp_dir, args):
    """Search the proteins against the six-frame translated genome, replacing any earlier resultDB."""
    for f in result_db.parent.glob('resultDB*'):
        f.unlink()
    tmp_dir.mkdir(parents=True, exist_ok=True)
    cmd = ['mmseqs', 'search', str(protein_db), str(genome_db), str(result_db), str(tmp_dir),
           '-s', str(args.sensitivity), '--num-iterations', str(args.iterations),
           '-e', str(args.evalue), '--min-length', str(args.min_orf_length),
           '--threads', str(args.threads), '--max-seqs', '1000', '-a']
    run_mmseqs(cmd, "Running MMseqs2 translated search")


def write_hit_table(protein_db, genome_db, result_db, output_file, threads):
    """Convert resultDB to the tab-separated hit table and report how many hits it holds."""
    cmd = ['mmseqs', 'convertalis', str(protein_db), str(genome_db), str(result_db), str(output_file),
           '--format-output', HIT_COLUMNS, '--threads', str(threads)]
    run_mmseqs(cmd, "Converting results to tabular format")
    if output_file.exists():
        with open(output_file) as f:
            n_hits = sum(1 for _ in f)
        print(f"\nTotal hits: {n_hits:,}")
        print(f"Output file: {output_file}")


def parse_args():
    p = argparse.ArgumentParser(description='MMseqs2 translated search of a proteome against a chromosome (the seed hits).')
    p.add_argument('--protein', required=True, help='Protein FASTA file (query)')
    p.add_argument('--genome', required=True, help='Genome FASTA file (target, can be soft-masked)')
    p.add_argument('--output', required=True, help='Output directory')
    p.add_argument('--chr', dest='chr_id', default=None, help='Chromosome name; names the output file chr<N>.mmseqs2.hits.tsv')
    p.add_argument('--threads', type=int, default=8, help='Number of threads (default: 8)')
    p.add_argument('--evalue', type=float, default=0.1, help='E-value threshold (default: 0.1)')
    p.add_argument('--sensitivity', type=float, default=7.5, help='MMseqs2 sensitivity 1-7.5 (default: 7.5 = max)')
    p.add_argument('--iterations', type=int, default=3, help='Profile search iterations (default: 3)')
    p.add_argument('--min-orf-length', type=int, default=15, help='Minimum ORF length in aa (default: 15)')
    return p.parse_args()


def main():
    args = parse_args()
    for label, path in (('Protein', args.protein), ('Genome', args.genome)):
        if not os.path.exists(path):
            print(f"ERROR: {label} file not found: {path}")
            sys.exit(1)
    output_dir = Path(args.output)
    db_dir = output_dir / 'mmseqs2_db'
    db_dir.mkdir(parents=True, exist_ok=True)
    protein_db, genome_db, result_db, tmp_dir = (db_dir / name for name in ('proteinDB', 'genomeDB', 'resultDB', 'tmp'))
    output_file = output_dir / (f'chr{args.chr_id}.mmseqs2.hits.tsv' if args.chr_id else 'all.mmseqs2.hits.tsv')

    report_mmseqs_version()
    create_db(args.protein, protein_db, 'protein')
    create_db(args.genome, genome_db, 'genome')
    translated_search(protein_db, genome_db, result_db, tmp_dir, args)
    write_hit_table(protein_db, genome_db, result_db, output_file, args.threads)


if __name__ == '__main__':
    main()
