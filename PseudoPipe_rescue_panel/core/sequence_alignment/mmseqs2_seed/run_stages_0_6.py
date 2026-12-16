#!/usr/bin/env python3
"""Stages 0-6 of the sequence pipeline: MMseqs2 hit table -> extended candidate loci, one chromosome at a time.

What it does
    Stage 0    splits the chromosome's MMseqs2 hit table into the two per-strand, BLAST-style hit files that the
               PseudoPipe stages read, keeping the hits with E-value < --evalue.
    Stages 2-6 run the inherited PseudoPipe stage classes on each strand: drop hits overlapping protein-coding exons
               (2), remove overlapping hits of the same query (3), merge adjacent hits of the same query (4), remove
               overlaps between different queries (5), extend the matches and write their sequences (6).
    A chromosome whose hit table is missing is skipped with a message.

Arguments
    --evalue E      E-value cutoff of stage 0 (default 1e-20; the production value is 1e-04)
    --chr N         chromosome to process; repeat the option for several (default: 1-22, X, Y)
    --out-label L   output folder name under <Pseudopipe_rescue_SEED_OUT>/downstream/ (default evalue_<E>, e.g. evalue_1e-20)

Environment (set by bin/env.sh; read after the arguments are parsed, so --help needs none of it; the script stops
with a message when one is unset)
    Pseudopipe_rescue_STAGES06    folder of the inherited PseudoPipe stages (base_stage.py, modules/stages/*.py)
    Pseudopipe_rescue_SEED_OUT    seed tree: reads output/chr<N>/chr<N>.mmseqs2.hits.tsv, writes downstream/<label>/
    Pseudopipe_rescue_REF_DIR     reference folder holding gencode.v48.annotation.gtf and the per-chromosome genome FASTA files

Outputs, under <Pseudopipe_rescue_SEED_OUT>/downstream/<label>/
    blast/processed/<N>_{P,M}_blastHits (+ .sorted)   stage 0 hit files, plus / minus strand
    pgenes/{plus,minus}/gff/<stage folder>/<N>.*       stage 2-6 GFF and FASTA files; stage logs in pgenes/<strand>/log/
    summary.json                                       per chromosome: hits per strand, survivors of each stage per
                                                       strand, extended total, elapsed seconds

Usage
    python3 run_stages_0_6.py --evalue 1e-04 --out-label evalue_1e-04_recovered --chr 21
"""

import argparse
import json
import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

ALL_CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X", "Y"]
HIT_FILE_HEADER = ['#query', 'chr', 'ident', 'overlap', 'del', 'insert', 'strand', 'query_start', 'query_end',
                   'query_len', 'chr_start', 'chr_end', 'eval', 'score']
STRAND_SUFFIX = {'+': 'P', '-': 'M'}


@dataclass
class Folders:
    """The three folders named by the environment (see the header)."""
    stages: Path      # Pseudopipe_rescue_STAGES06
    seed_out: Path    # Pseudopipe_rescue_SEED_OUT
    reference: Path   # Pseudopipe_rescue_REF_DIR


def folders_from_environment():
    """Read Pseudopipe_rescue_STAGES06, Pseudopipe_rescue_SEED_OUT and Pseudopipe_rescue_REF_DIR; stop with a message when one is unset."""
    values = []
    for name, meaning in [("Pseudopipe_rescue_STAGES06", "folder of the inherited PseudoPipe stage classes"),
                          ("Pseudopipe_rescue_SEED_OUT", "seed tree with output/chr<N>/ hit tables"),
                          ("Pseudopipe_rescue_REF_DIR", "reference folder with the GENCODE GTF and genome FASTA files")]:
        value = os.environ.get(name)
        if not value:
            sys.exit(f"{name} is not set ({meaning}); source bin/env.sh first")
        values.append(Path(value))
    return Folders(*values)


def import_stage_classes(stages_dir):
    """Make the inherited PseudoPipe package importable; return stages 2-6 in running order, each with the name
    of its count in summary.json."""
    sys.path.insert(0, str(stages_dir))
    from modules.stages.filter_ensembl_gene_stage import FilterEnsemblGeneStage
    from modules.stages.remove_overlap_same_query_stage import RemoveOverlapSameQueryStage
    from modules.stages.merge_matches_same_query_stage import MergeMatchesSameQueryStage
    from modules.stages.remove_overlap_all_query_stage import RemoveOverlapAllQueryStage
    from modules.stages.extend_matches_stage import ExtendMatchesStage
    return [("ensembl", FilterEnsemblGeneStage), ("dedup", RemoveOverlapSameQueryStage),
            ("merged", MergeMatchesSameQueryStage), ("overlap", RemoveOverlapAllQueryStage),
            ("extended", ExtendMatchesStage)]


@dataclass
class StageConfig:
    """What the stage classes read: output_dir (all), genome_dir (stage 6), ensembl_gtf or else gencode_gtf (stage 2)."""
    output_dir: str
    genome_dir: str
    gencode_gtf: str
    ensembl_gtf: Optional[str] = None


def split_hits_by_strand(hits_tsv, out_dir, evalue_cutoff, chromosomes=None):
    """Stage 0. Write the hits of the MMseqs2 table (query target pident alnlen mismatch gapopen qstart qend tstart
    tend evalue bits [qlen tlen]) with E-value < evalue_cutoff on the chromosomes listed (all when None) to
    <out_dir>/<chr>_{P,M}_blastHits: a header line, then 14 tab-separated columns per hit, the strand read from the
    orientation of the target coordinates (written ascending), query_len '0' when absent. Each file is then sorted
    into <file>.sorted by chr_start, E-value, score descending. Returns {(chromosome, 'P'|'M'): unsorted file}."""
    out_dir.mkdir(parents=True, exist_ok=True)
    open_files = {}
    total_read = total_kept = 0
    print(f"Processing: {hits_tsv}")
    print(f"E-value cutoff: {evalue_cutoff}")
    with open(hits_tsv) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            fields = line.split('\t')
            if len(fields) < 12:
                continue
            total_read += 1
            query, chrom, ident, alnlen, mismatch, gapopen, qstart, qend = fields[:8]
            tstart, tend = int(fields[8]), int(fields[9])
            evalue_str, score = fields[10], fields[11]
            if float(evalue_str) >= evalue_cutoff:
                continue
            if chromosomes and chrom not in chromosomes:
                continue
            if tend < tstart:
                strand, tstart, tend = '-', tend, tstart
            else:
                strand = '+'
            qlen = fields[12] if len(fields) > 12 else '0'
            total_kept += 1
            key = (chrom, STRAND_SUFFIX[strand])
            if key not in open_files:
                open_files[key] = open(out_dir / f"{chrom}_{key[1]}_blastHits", 'w')
                open_files[key].write('\t'.join(HIT_FILE_HEADER) + '\n')
            open_files[key].write('\t'.join([query, chrom, ident, alnlen, mismatch, gapopen, strand, qstart, qend,
                                             qlen, str(tstart), str(tend), evalue_str, score]) + '\n')
    output_files = {}
    for key, fh in open_files.items():
        fh.close()
        output_files[key] = fh.name
    print(f"\nTotal lines read:    {total_read:,}")
    print(f"Kept (E < {evalue_cutoff}): {total_kept:,}")
    print(f"Created {len(output_files)} chromosome/strand files")
    print("Sorting output files...")
    for filepath in output_files.values():
        if os.system(f'sort -k 11,11n -k 13,13g -k 12,12nr {filepath} > {filepath}.sorted') != 0:
            print(f"Warning: Sort failed for {filepath}")
    print("MMseqs2 processing complete!")
    return output_files


def count_hits(hit_file):
    """Number of non-empty, non-comment lines of a hit file (0 when it is missing or empty)."""
    if not hit_file.exists() or hit_file.stat().st_size == 0:
        return 0
    with open(hit_file) as f:
        return sum(1 for line in f if line.strip() and not line.startswith('#'))


def run_chromosome(chr_id, evalue, out_root, folders, stages):
    """Stages 0-6 for one chromosome into out_root; returns its summary.json entry (None when the hit table is missing)."""
    hits_file = folders.seed_out / "output" / f"chr{chr_id}" / f"chr{chr_id}.mmseqs2.hits.tsv"
    if not hits_file.exists():
        print(f"  SKIP chr{chr_id}: hits file not found ({hits_file})")
        return None
    t0 = time.time()
    stats = {"chr": chr_id}
    hits_dir = out_root / "blast" / "processed"
    split_hits_by_strand(hits_file, hits_dir, evalue, chromosomes=[chr_id])
    stats["hits_P"] = count_hits(hits_dir / f"{chr_id}_P_blastHits.sorted")
    stats["hits_M"] = count_hits(hits_dir / f"{chr_id}_M_blastHits.sorted")
    stats["hits_total"] = stats["hits_P"] + stats["hits_M"]
    print(f"  Stage 0: {stats['hits_total']:,} hits (P={stats['hits_P']:,} M={stats['hits_M']:,})")
    config = StageConfig(output_dir=str(out_root), genome_dir=str(folders.reference),
                         gencode_gtf=str(folders.reference / "gencode.v48.annotation.gtf"))
    for strand in ("plus", "minus"):
        for count_name, stage_class in stages:
            stats[f"{count_name}_{strand[0].upper()}"] = stage_class(chr_id, strand, config).run().num_candidates
    stats["extended_total"] = stats["extended_P"] + stats["extended_M"]
    stats["elapsed_s"] = round(time.time() - t0, 1)
    return stats


def main():
    parser = argparse.ArgumentParser(description="Stages 0-6: MMseqs2 hit table -> extended candidate loci, per chromosome")
    parser.add_argument("--evalue", type=float, default=1e-20, help="E-value cutoff of stage 0 (default 1e-20)")
    parser.add_argument("--chr", dest="chromosomes", metavar="CHROMS", action="append", default=None,
                        help="chromosome to process; repeat for several (default: all)")
    parser.add_argument("--out-label", default=None,
                        help="output folder name under Pseudopipe_rescue_SEED_OUT/downstream/ (default: evalue_<E>)")
    args = parser.parse_args()
    folders = folders_from_environment()
    stages = import_stage_classes(folders.stages)
    chromosomes = args.chromosomes or ALL_CHROMOSOMES
    label = args.out_label or f"evalue_{args.evalue:.0e}".replace("+", "")
    out_root = folders.seed_out / "downstream" / label
    print(f"Chromosomes: {', '.join(chromosomes)}")
    print(f"Output: {out_root}")

    all_stats = {}
    for chr_id in chromosomes:
        print(f"\nchr{chr_id}")
        stats = run_chromosome(chr_id, args.evalue, out_root, folders, stages)
        if stats:
            all_stats[chr_id] = stats
            print(f"  → {stats['extended_total']:,} extended seqs  ({stats['elapsed_s']}s)")

    print(f"\nSUMMARY — E < {args.evalue}")
    print(f"{'Chr':>5} {'Hits':>10} {'Merged':>10} {'Extended':>10} {'Time':>8}")
    print("-" * 50)
    total_hits = total_extended = 0
    for chr_id in chromosomes:
        if chr_id not in all_stats:
            continue
        stats = all_stats[chr_id]
        total_hits += stats["hits_total"]
        total_extended += stats["extended_total"]
        merged = stats["merged_P"] + stats["merged_M"]
        print(f"{chr_id:>5} {stats['hits_total']:>10,} {merged:>10,} {stats['extended_total']:>10,} {stats['elapsed_s']:>7.0f}s")
    print("-" * 50)
    print(f"{'TOTAL':>5} {total_hits:>10,} {'':>10} {total_extended:>10,}")

    summary_path = out_root / "summary.json"
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    with open(summary_path, 'w') as f:
        json.dump(all_stats, f, indent=2, default=str)
    print(f"\nSaved: {summary_path}")


if __name__ == '__main__':
    main()
