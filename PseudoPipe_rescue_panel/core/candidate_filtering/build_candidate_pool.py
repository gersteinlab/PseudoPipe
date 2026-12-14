#!/usr/bin/env python3
"""build_candidate_pool.py -- the candidate pool from the stage-14 GFFs, and the labelled rescue-candidate table.

    build_candidate_pool.py build --tfasty-root <dir> --out-dir <dir> [--ident-floor 0.30]
    build_candidate_pool.py assemble --out-dir <dir>

build
    Reads every <tfasty-root>/chr*/pgenes/*/pgenes/*.sptrembl.all.gff (the 32-column PseudoPipe stage-14 table, one
    file per chromosome and strand, taken in sorted path order) and gives each alignment a stable id C0000001, C0000002,
    ... in that order. Rows with unusable coordinates (missing, end <= start, strand not +/-) and rows whose identity
    is missing or below --ident-floor are dropped; everything else is kept, with a note on why the alignment looks
    marginal (low_cov: coverage < 0.70; fragmented: >= 3 indels/shifts or > 1 exon; has_stops; borderline_eval:
    E-value > 1e-10). Writes
        <out-dir>/candidates_raw.tsv      header + one row per candidate: cand_id chrom start end strand parent_ensp
                                          gene_id coverage identity expect n_ins n_dels n_shifts n_stops n_exons
                                          class_old class_new marginal_reason   (GFF 1-based coordinates, chr-prefixed)
        <out-dir>/candidates.bed          BED6 of the same candidates, 0-based half-open; score = identity x 1000
    and prints the md5 of every input GFF, the row counts and the md5 of both outputs.

assemble
    Joins candidates_raw.tsv with the overlap results of filter_candidates.sh corroborate, read from <out-dir>:
        not_in_v1.bed                     the candidates no PseudoPipe v1 call overlaps (cand_id in column 4; a missing
                                          file counts as no candidate outside v1, so every row gets in_v1 = 1)
        flags_not_in_v1/<name>.candids.txt  one cand_id per line, for gencode_v27 gencode_v43 gencode_v48 gencode_2way
                                          ensembl114 any_pseudo cds_overlap   (a missing file counts as no overlap)
    and writes <out-dir>/rescue_candidates.tsv: the 18 pool columns, in_v1 (0/1), the seven overlap flags (0/1),
    five placeholder columns for structure and age scores that are always NA (qtmscore alntmscore age_myr
    oldest_species age_verdict), evidence_tier and rescue_flag. evidence_tier is 'annotation' when the candidate is
    not in v1, overlaps no protein-coding CDS and overlaps an annotated pseudogene (any_pseudo), 'cds_excluded' when
    it overlaps a protein-coding CDS, 'none' otherwise; rescue_flag is 1 exactly for the 'annotation' tier.

Exit status 1 with an ERROR line when no GFF matches (build) or when candidates_raw.tsv is missing (assemble); the
other inputs of assemble are optional as described above.
"""
import argparse
import csv
import glob
import hashlib
import os
import sys

IDENT_FLOOR = 0.30        # default --ident-floor: alignments below this identity leave the pool
LOW_COV = 0.70            # coverage below this is noted as low_cov
BORDERLINE_EVAL = 1e-10   # an E-value above this is noted as borderline_eval

POOL_COLUMNS = ["cand_id", "chrom", "start", "end", "strand", "parent_ensp", "gene_id",
                "coverage", "identity", "expect", "n_ins", "n_dels", "n_shifts",
                "n_stops", "n_exons", "class_old", "class_new", "marginal_reason"]
FLAG_NAMES = ["gencode_v27", "gencode_v43", "gencode_v48", "gencode_2way", "ensembl114", "any_pseudo", "cds_overlap"]
NA_COLUMNS = ["qtmscore", "alntmscore", "age_myr", "oldest_species", "age_verdict"]
TABLE_COLUMNS = POOL_COLUMNS + ["in_v1"] + FLAG_NAMES + NA_COLUMNS + ["evidence_tier", "rescue_flag"]


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def to_float(x, default=None):
    try:
        return float(x)
    except (ValueError, TypeError):
        return default


def to_int(x, default=0):
    try:
        return int(float(x))
    except (ValueError, TypeError):
        return default


# ---------------------------------------------------------------- build

def marginal_reasons(cov, n_ins, n_dels, n_shifts, n_stops, n_exons, expect):
    """Why the alignment looks marginal: the applicable notes joined by ';', or 'none'."""
    r = []
    if cov is not None and cov < LOW_COV:
        r.append("low_cov")
    if (n_ins + n_dels + n_shifts) >= 3 or n_exons > 1:
        r.append("fragmented")
    if n_stops >= 1:
        r.append("has_stops")
    if expect is not None and expect > BORDERLINE_EVAL:
        r.append("borderline_eval")
    return ";".join(r) if r else "none"


def read_gff_rows(path):
    """The data rows of one stage-14 GFF as field lists: the header line, blank lines and lines with fewer than
    29 tab-separated fields are skipped."""
    with open(path) as fh:
        fh.readline()
        for line in fh:
            if not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) >= 29:
                yield c


def build_pool(gff_files, out_bed, out_tsv, ident_floor):
    """Parse the GFF files in the order given into candidates.bed and candidates_raw.tsv; print the counts."""
    print(f"[build] {len(gff_files)} gff files")
    n_total = n_kept = n_below_floor = n_badcoord = 0
    bed_rows, tsv_rows = [], []
    for path in gff_files:
        for c in read_gff_rows(path):
            n_total += 1
            chrom, strand, parent, gene_id = c[0], c[6], c[7], c[8]
            start, end = to_int(c[4], -1), to_int(c[5], -1)
            cov, expect, ident = to_float(c[13]), to_float(c[18]), to_float(c[19])
            n_ins, n_dels, n_shifts, n_stops = to_int(c[14]), to_int(c[15]), to_int(c[16]), to_int(c[17])
            n_exons = to_int(c[22], 1)
            if start < 0 or end < 0 or end <= start or strand not in ("+", "-"):
                n_badcoord += 1
                continue
            if ident is None or ident < ident_floor:
                n_below_floor += 1
                continue
            n_kept += 1
            cand_id = f"C{n_kept:07d}"
            if not chrom.startswith("chr"):
                chrom = "chr" + chrom
            bed_rows.append(f"{chrom}\t{start - 1}\t{end}\t{cand_id}\t{int(round(ident * 1000))}\t{strand}")
            tsv_rows.append("\t".join(str(x) for x in [
                cand_id, chrom, start, end, strand, parent, gene_id,
                f"{cov:.4f}" if cov is not None else "NA",
                f"{ident:.4f}",
                f"{expect:.3g}" if expect is not None else "NA",
                n_ins, n_dels, n_shifts, n_stops, n_exons, c[27], c[28],
                marginal_reasons(cov, n_ins, n_dels, n_shifts, n_stops, n_exons, expect),
            ]))
    with open(out_bed, "w") as fh:
        fh.write("\n".join(bed_rows) + "\n")
    with open(out_tsv, "w") as fh:
        fh.write("\t".join(POOL_COLUMNS) + "\n")
        fh.write("\n".join(tsv_rows) + "\n")
    print(f"[build] total_rows={n_total} kept={n_kept} "
          f"below_ident_floor({ident_floor})={n_below_floor} bad_coord={n_badcoord}")
    print(f"[build] wrote {out_bed} and {out_tsv}")


def cmd_build(a):
    os.makedirs(a.out_dir, exist_ok=True)
    pattern = f"{a.tfasty_root}/chr*/pgenes/*/pgenes/*.sptrembl.all.gff"
    files = sorted(glob.glob(pattern))
    print(f"[pool] init: {len(files)} GFF files: " + ", ".join(os.path.relpath(f, a.tfasty_root) for f in files))
    for f in files:
        print(f"[pool]   md5 {md5(f)}  {f}")
    if not files:
        print(f"ERROR: no files match {pattern}")
        sys.exit(1)
    tsv, bed = f"{a.out_dir}/candidates_raw.tsv", f"{a.out_dir}/candidates.bed"
    build_pool(files, bed, tsv, a.ident_floor)
    print(f"[pool] md5 tsv {md5(tsv)} bed {md5(bed)}; rows {sum(1 for _ in open(bed))}")


# ---------------------------------------------------------------- assemble

def read_ids(path):
    """The non-blank lines of a one-id-per-line file as a set; empty when the file does not exist."""
    if not os.path.exists(path):
        return set()
    with open(path) as fh:
        return {ln.strip() for ln in fh if ln.strip()}


def read_bed_names(path):
    """Column 4 of a BED file as a set; empty when the file does not exist."""
    if not os.path.exists(path):
        return set()
    with open(path) as fh:
        return {ln.split("\t")[3] for ln in fh}


def assemble_table(raw_tsv, flags_dir, not_in_v1_bed, out_tsv):
    """Label every pool row with its overlap flags, evidence tier and rescue flag; print the counts."""
    not_in_v1 = read_bed_names(not_in_v1_bed)
    flags = {name: read_ids(os.path.join(flags_dir, f"{name}.candids.txt")) for name in FLAG_NAMES}
    n_rows = n_rescue = 0
    with open(raw_tsv) as fh, open(out_tsv, "w") as out:
        out.write("\t".join(TABLE_COLUMNS) + "\n")
        for r in csv.DictReader(fh, delimiter="\t"):
            cid = r["cand_id"]
            in_v1 = 0 if cid in not_in_v1 else 1
            hit = {name: 1 if cid in ids else 0 for name, ids in flags.items()}
            if in_v1 == 0 and hit["any_pseudo"] and not hit["cds_overlap"]:
                tier, rescue = "annotation", 1
            else:
                tier, rescue = ("cds_excluded" if hit["cds_overlap"] else "none"), 0
            n_rows += 1
            n_rescue += rescue
            out.write("\t".join(str(x) for x in
                                [r[col] for col in POOL_COLUMNS] + [in_v1] + [hit[name] for name in FLAG_NAMES]
                                + ["NA"] * len(NA_COLUMNS) + [tier, rescue]) + "\n")
    print(f"[assemble] rows={n_rows} rescue_flag=1: {n_rescue} (annotation={n_rescue} structure=0 age=0)")
    print(f"[assemble] wrote {out_tsv}")


def cmd_assemble(a):
    raw = f"{a.out_dir}/candidates_raw.tsv"
    if not os.path.exists(raw):
        sys.exit(f"ERROR: missing {raw}")
    assemble_table(raw, f"{a.out_dir}/flags_not_in_v1", f"{a.out_dir}/not_in_v1.bed",
                   f"{a.out_dir}/rescue_candidates.tsv")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    b = sub.add_parser("build", help="stage-14 GFFs -> candidates_raw.tsv + candidates.bed")
    b.add_argument("--tfasty-root", required=True, help="directory holding chr*/pgenes/*/pgenes/*.sptrembl.all.gff")
    b.add_argument("--out-dir", required=True, help="where candidates_raw.tsv and candidates.bed are written (created if absent)")
    b.add_argument("--ident-floor", type=float, default=IDENT_FLOOR, help=f"minimum identity kept (default {IDENT_FLOOR})")
    s = sub.add_parser("assemble", help="pool + overlap flags -> rescue_candidates.tsv")
    s.add_argument("--out-dir", required=True, help="the build directory holding candidates_raw.tsv, flags_not_in_v1/, not_in_v1.bed")
    a = ap.parse_args()
    cmd_build(a) if a.command == "build" else cmd_assemble(a)


if __name__ == "__main__":
    main()
