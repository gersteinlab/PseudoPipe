#!/usr/bin/env python3
"""
Generate PseudoPipe GTF with parent protein / transcript / gene IDs.
Incorporate GENCODE overlap logic to assign Known/Novel status and map Transcript IDs.
"""

import argparse
import pathlib
import csv
import sys
import urllib.request
import urllib.parse
from collections import defaultdict, Counter
import matplotlib.pyplot as plt
import numpy as np

# ------------------------------------------------------------
# Overlap Logic Utilities
# ------------------------------------------------------------

def calculate_level(ps, pe, gs, ge):
    """
    Calculate overlap level between a PseudoPipe gene and a GENCODE pseudogene 
    using interval-based Jaccard index (IoU).

    All coordinates assumed 1-based, closed intervals (GTF convention).

    Returns: (level, IoU)
    """

    L_p = pe - ps + 1
    L_g = ge - gs + 1
    L_n = max(0, min(pe, ge) - max(ps, gs) + 1)

    IoU = L_n / (L_p + L_g - L_n)

    if IoU >= 0.95:
        return 1, IoU
    elif IoU >= 0.7:
        return 2, IoU
    elif IoU >= 0.5:
        return 3, IoU
    elif IoU >= 0.1:
        return 4, IoU
    else:
        return 5, IoU


def plot_iou_histogram(iou_values, outdir, outfile_prefix):
    fig, ax = plt.subplots(figsize=(10, 6))

    bins = np.arange(0, 1.05, 0.05)

    ax.hist(iou_values, bins=bins, edgecolor='black')

    ax.set_xticks(bins)
    ax.set_xticklabels([f"{x:.2f}" for x in bins], rotation=45)

    ax.set_xlabel("IoU (Jaccard Index)")
    ax.set_ylabel("Number of Pseudogenes")
    ax.set_title("IoU Distribution (0.05 Bin Width)")

    out_plot = pathlib.Path(outdir) / f"{outfile_prefix}_iou_histogram.png"
    plt.tight_layout()
    plt.savefig(out_plot, dpi=300)
    plt.close()

    print(f"[INFO] IoU histogram saved to {out_plot}", file=sys.stderr)


def parse_gencode_pseudogenes(gtf_path):
    genes = defaultdict(lambda: defaultdict(list))

    print(f"[INFO] Parsing GENCODE reference: {gtf_path}", file=sys.stderr)

    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue

            cols = line.rstrip().split("\t")
            if len(cols) < 9 or cols[2] != "transcript":
                continue
            if "pseudogene" not in cols[8]:
                continue

            attrs = {}
            for a in cols[8].split(";"):
                a = a.strip()
                if not a:
                    continue
                parts = a.split(" ", 1)
                if len(parts) == 2:
                    attrs[parts[0]] = parts[1].replace('"', '')

            enst_id = attrs.get('gene
            _id', 'unknown').split('.')[0]
            chrom = cols[0]
            strand = cols[6]

            genes[chrom][strand].append({
                'id': enst_id,
                'start': int(cols[3]),
                'end': int(cols[4]),
            })

    for chrom in genes:
        for strand in genes[chrom]:
            genes[chrom][strand].sort(key=lambda x: x['start'])

    return genes


def find_overlapping_genes(chrom, strand, ps, pe, gencode_ref):
    if chrom not in gencode_ref or strand not in gencode_ref[chrom]:
        return []

    candidates = gencode_ref[chrom][strand]
    overlapping = []

    for g in candidates:
        if g['start'] > pe:
            break
        if g['end'] >= ps:
            overlapping.append(g)

    return overlapping


# ------------------------------------------------------------
# BioMart & Legacy Mapping
# ------------------------------------------------------------

def load_mapping(tsv_path):
    prot2trans, trans2gene = {}, {}

    with open(tsv_path) as f:
        for row in csv.reader(f, delimiter="\t"):
            if len(row) != 3:
                continue
            prot, trans, gene = row
            prot2trans[prot.split(".")[0]] = trans
            trans2gene[trans] = gene

    return prot2trans, trans2gene


def process_all_gff(gff_path):
    with open(gff_path) as f:
        next(f)
        for line in f:
            row = line.rstrip("\n").split("\t")
            if len(row) < 29 or "GENE" in line:
                continue
            yield [row[0], row[4], row[5], row[6], row[7], *row[13:21], row[28]]


# ------------------------------------------------------------
# Main Execution
# ------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir", help="ppipe_output directory")
    ap.add_argument("outfile_prefix", help="Prefix for output GTF")
    ap.add_argument("--gencode", required=True, help="Path to GENCODE GTF")
    args = ap.parse_args()

    outdir = pathlib.Path(args.outdir).resolve()
    cache = outdir / "ensp_to_enst_ensg.tsv"

    prot2trans, trans2gene = load_mapping(cache)
    gencode_ref = parse_gencode_pseudogenes(args.gencode)

    records = []
    level_counts = Counter()
    iou_values = []

    for strand_dir in ["plus", "minus"]:
        gff_dir = outdir / "pgenes" / strand_dir / "pgenes"

        for gff_file in gff_dir.glob("*.all.gff"):
            for row in process_all_gff(gff_file):

                chrom = "chr" + row[0]
                ps, pe, pstrand = int(row[1]), int(row[2]), row[3]
                parent_protein = row[4].split(".")[0]
                ptype = "Processed" if "PSSD" in row[-1] else "Unprocessed"

                best_lvl = 5
                best_iou = 0.0
                matched_id = f"PP_{parent_protein}_{ps}"

                overlapping_genes = find_overlapping_genes(
                    chrom, pstrand, ps, pe, gencode_ref
                )

                for g in overlapping_genes:
                    lvl, iou = calculate_level(ps, pe, g['start'], g['end'])
                    if lvl < best_lvl:
                        best_lvl = lvl
                        best_iou = iou
                        if lvl <= 3:
                            matched_id = g['id']

                iou_values.append(best_iou)
                level_counts[best_lvl] += 1

                pgene_status = (
                    "Overlaps GENCODE Pseudogene"
                    if best_lvl <= 3 else
                    "Novel Pseudogene"
                )

                parent_trans = prot2trans.get(parent_protein, ".")
                parent_gene = trans2gene.get(parent_trans, ".")

                attrs = [
                    f'gene_id "{matched_id}"',
                    f'gene_type "{ptype}"',
                    f'pgene_status "{pgene_status}"',
                    f'PseudoPipe_support_level "{best_lvl}"',
                    f'parent_transcript_id "{parent_trans}"',
                    f'parent_protein_id "{parent_protein}"',
                    f'parent_gene_id "{parent_gene}"'
                ]

                records.append([
                    chrom,
                    "PseudoPipe",
                    "transcript",
                    str(ps),
                    str(pe),
                    ".",
                    pstrand,
                    ".",
                    "; ".join(attrs) + ";"
                ])

    records.sort(key=lambda x: (x[0], int(x[3])))

    out_gtf = outdir / f"{args.outfile_prefix}.gtf"

    with open(out_gtf, "w") as f:
        f.write("##gtf-version 2.2\n")
        for r in records:
            f.write("\t".join(r) + "\n")

    if iou_values:
        plot_iou_histogram(iou_values, outdir, args.outfile_prefix)

    print("\n--- Overlap Level Summary ---", file=sys.stderr)
    for lvl in sorted(level_counts.keys()):
        status = "KNOWN" if lvl <= 3 else "NOVEL"
        print(f"Level {lvl} ({status}): {level_counts[lvl]} records", file=sys.stderr)

    print("------------------------------\n", file=sys.stderr)
    print(f"[DONE] GTF written to {out_gtf}\n")

    print("Total records:", len(records))
    print("Total IoU values:", len(iou_values))
    print("Level 5 count:", level_counts[5])
    print("IoU < 0.1 count:", sum(1 for x in iou_values if x < 0.1))


if __name__ == "__main__":
    main()