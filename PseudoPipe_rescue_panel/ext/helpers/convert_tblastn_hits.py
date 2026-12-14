#!/usr/bin/env python3
"""Reformat PseudoPipe v1 TBLASTN output (tabular, one split*.Out per query batch) into the BED-like hit table that the
template selector reads (select_templates.py; installed as data/pseudopipe_output/ppipe_exons_hits.bed). The shipped chr21
slice of that table was produced the same way; this script reconstructs the format column for column:
    chr<subject>  sstart  send  query_ENSP  evalue  pident:length:mismatch:gapopen:qstart:qend  chr<subject>_sstart_send  (send-sstart)
    convert_tblastn_hits.py --blast-dir <dir with split*.Out> --out <ppipe_exons_hits.bed> [--chr 21 ...]
Input columns (BLAST -outfmt 6): qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore."""
import argparse, glob, os, sys

ap = argparse.ArgumentParser()
ap.add_argument("--blast-dir", required=True)
ap.add_argument("--pattern", default="split*.Out")
ap.add_argument("--out", required=True)
ap.add_argument("--chr", action="append", default=None, help="keep only these chromosomes (bare names); default all")
a = ap.parse_args()
keep = set(a.chr) if a.chr else None
files = sorted(glob.glob(os.path.join(a.blast_dir, a.pattern)))
if not files:
    sys.exit(f"[convert] no {a.pattern} under {a.blast_dir}")
n = 0
with open(a.out, "w") as o:
    for f in files:
        for ln in open(f):
            p = ln.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            q, s, pid, length, mism, gap, qs, qe, ss, se, ev = p[:11]
            chrom = s if s.startswith("chr") else f"chr{s}"
            if keep is not None and chrom[3:] not in keep:
                continue
            o.write(f"{chrom}\t{ss}\t{se}\t{q}\t{ev.strip()}\t{pid}:{length}:{mism}:{gap}:{qs}:{qe}\t{chrom}_{ss}_{se}\t{int(se) - int(ss)}\n")
            n += 1
print(f"[convert] {n} hits from {len(files)} files -> {a.out}")
