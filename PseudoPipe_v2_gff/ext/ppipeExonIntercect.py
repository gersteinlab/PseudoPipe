#!/usr/bin/env python3

import argparse
import pathlib
import subprocess
import sys
import re

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

def run_cmd(cmd):
    print(f"[CMD] {cmd}", file=sys.stderr)
    result = subprocess.run(cmd, shell=True)
    if result.returncode != 0:
        sys.exit(f"[ERROR] Command failed: {cmd}")

def extract_attr(attr_string, key):
    """Extract value from GTF attribute field"""
    match = re.search(rf'{key} "([^"]+)"', attr_string)
    return match.group(1) if match else "."

# ------------------------------------------------------------
# Main
# ------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ppipe-gtf", required=True)
    ap.add_argument("--gencode-gtf", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--prefix", default="ppipe_exon_overlap")
    ap.add_argument("--strand", action="store_true")
    args = ap.parse_args()

    outdir = pathlib.Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    tmp_exons = outdir / "gencode.exons.gtf"
    tmp_ppipe_sorted = outdir / "ppipe.sorted.gtf"
    tmp_exons_sorted = outdir / "gencode.exons.sorted.gtf"
    tmp_intersect = outdir / "tmp.intersect.tsv"

    # ------------------------------------------------------------
    # Extract protein coding exons 
    # ------------------------------------------------------------
    run_cmd(f"""awk -F'\t' '$3 == "exon" && ($9 ~ /gene_type "protein_coding"/ || $9 ~ /gene_biotype "protein_coding"/)' {args.gencode_gtf} > {tmp_exons}""")
    
    # ------------------------------------------------------------
    # Sort
    # ------------------------------------------------------------
    run_cmd(f"sort -k1,1 -k4,4n {args.ppipe_gtf} > {tmp_ppipe_sorted}")
    run_cmd(f"sort -k1,1 -k4,4n {tmp_exons} > {tmp_exons_sorted}")

    strand_flag = "-s" if args.strand else ""

    # ------------------------------------------------------------
    # Run bedtools with overlap length
    # ------------------------------------------------------------
    run_cmd(
        f"bedtools intersect {strand_flag} "
        f"-a {tmp_ppipe_sorted} -b {tmp_exons_sorted} "
        f"-wo > {tmp_intersect}"
    )

    # ------------------------------------------------------------
    # Parse + filter + write final output
    # ------------------------------------------------------------
    out_file = outdir / f"{args.prefix}.tsv"
    overlap_count = 0
    with open(tmp_intersect) as fin, open(out_file, "w") as fout:

        fout.write(
            "pp_chr\tpp_start\tpp_end\tpp_gene_id\t"
            "gencode_source\tg_start\tg_end\tg_gene_id\t"
            "overlap_bp\n"
        )

        for line in fin:
            cols = line.rstrip().split("\t")

            overlap_bp = int(cols[-1])
            if overlap_bp < 1:
                continue
            else: 
                overlap_count += 1 

            # PseudoPipe fields (A)
            pp_chr = cols[0]
            pp_start = cols[3]
            pp_end = cols[4]
            pp_attrs = cols[8]
            pp_gene_id = extract_attr(pp_attrs, "gene_id")

            # GENCODE exon fields (B)
            g_source = cols[10]   # HAVANA / ENSEMBL
            g_start = cols[12]
            g_end = cols[13]
            g_attrs = cols[17]
            g_gene_id = extract_attr(g_attrs, "gene_id")

            fout.write(
                f"{pp_chr}\t{pp_start}\t{pp_end}\t{pp_gene_id}\t"
                f"{g_source}\t{g_start}\t{g_end}\t{g_gene_id}\t"
                f"{overlap_bp}\n"
            )

    print(f"Total of {overlap_count} overlaps found")
    print(f"[DONE] Overlaps written to {out_file}", file=sys.stderr)

if __name__ == "__main__":
    main()