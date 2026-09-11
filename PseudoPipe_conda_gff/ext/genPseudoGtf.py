#!/usr/bin/env python3
import os
import sys

# setup the path so Python can find utility file
script_dir = os.path.dirname(os.path.realpath(__file__))
sys.path.append(script_dir)

import argparse
import pathlib
import csv
from collections import defaultdict, Counter

# import functions from pp_utils,py
from pp_utils import calculate_overlap_metrics, parse_gencode, load_pghum_mapping

def load_mapping(tsv_path):
    prot2trans, trans2gene = {}, {}
    if not pathlib.Path(tsv_path).exists():
        return prot2trans, trans2gene
    with open(tsv_path) as f:
        for row in csv.reader(f, delimiter="\t"):
            if len(row) == 3:
                p, t, g = row
                prot2trans[p.split(".")[0]] = t
                trans2gene[t] = g
    return prot2trans, trans2gene

def process_all_gff(gff_path):
    with open(gff_path) as f:
        next(f)
        for line in f:
            row = line.rstrip("\n").split("\t")
            if len(row) >= 29 and "GENE" not in line:
                yield [row[0], row[4], row[5], row[6], row[7], *row[13:21], row[28]]

def find_overlapping_genes(chrom, strand, ps, pe, gencode_ref):
    if chrom not in gencode_ref or strand not in gencode_ref[chrom]: return []
    return [g for g in gencode_ref[chrom][strand] if g['start'] <= pe and g['end'] >= ps]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True, help="ppipe_output directory")
    ap.add_argument("--outfile_prefix",  default="ppipe_final_output", help="Prefix for output GTF")
    ap.add_argument("--gencode", required=True, help="Path to GENCODE GTF")
    ap.add_argument("--pghum_file", required=True, help="Path to ppResult text file")
    args = ap.parse_args()

    outdir = pathlib.Path(args.outdir).resolve()
    cache = outdir / "ensp_to_enst_ensg.tsv"
    
    prot2trans, trans2gene = load_mapping(cache)
    gencode_ref = parse_gencode(args.gencode) 
    pghum_lookup = load_pghum_mapping(args.pghum_file)

    records = []
    metrics_rows = []
    level_counts = Counter()

    for strand_dir in ["plus", "minus"]:
        gff_dir = outdir / "pgenes" / strand_dir / "pgenes"
        for gff_file in gff_dir.glob("*.all.gff"):
            for row in process_all_gff(gff_file):
                raw_chrom = row[0]
                chrom_with_chr = raw_chrom if raw_chrom.startswith("chr") else "chr" + raw_chrom
                ps, pe, pstrand = int(row[1]), int(row[2]), row[3]
                parent_protein = row[4].split(".")[0]
                ptype = "Processed" if "PSSD" in row[-1] else "Unprocessed"

                lookup_key = (raw_chrom, ps, pe, pstrand)
                pghum_id = pghum_lookup.get(lookup_key)
                
                if not pghum_id:
                    continue

                best_lvl = 5
                best_iou = 0.0
                matched_id = f"{parent_protein}"

                overlapping_genes = find_overlapping_genes(chrom_with_chr, pstrand, ps, pe, gencode_ref)
                for g in overlapping_genes:
                    lvl, iou = calculate_overlap_metrics(ps, pe, g['start'], g['end'])
                    if lvl < best_lvl:
                        best_lvl = lvl
                        best_iou = iou
                        if lvl <= 3:
                            matched_id = g['id']
                    elif lvl == best_lvl and iou > best_iou:
                        best_iou = iou

                level_counts[best_lvl] += 1

                # logic: gene_id uses PGHUM if Novel, otherwise matched_id (ENSG)
                if best_lvl <= 3:
                    final_gene_id = matched_id
                    pgene_status = "Known"
                else:
                    final_gene_id = pghum_id
                    pgene_status = "Novel"

                p_trans = prot2trans.get(parent_protein, ".")
                p_gene = trans2gene.get(p_trans, ".")
                
                # Attributes list EXACTLY as requested
                attrs = [
                    f'gene_id "{final_gene_id}"',
                    f'gene_type "{ptype}"',
                    f'pgene_status "{pgene_status}"',
                    f'pseudopipe_support_level "{best_lvl}"',
                    f'parent_transcript_id "{p_trans}"',
                    f'parent_protein_id "{parent_protein}"',
                    f'parent_gene_id "{p_gene}"'
                ]

                records.append([
                    chrom_with_chr, "PseudoPipe", "gene",
                    str(ps), str(pe), ".", pstrand, ".", "; ".join(attrs) + ";"
                ])

                metrics_rows.append([
                    pghum_id, chrom_with_chr, str(ps), str(pe), pstrand,
                    str(pe - ps + 1), f"{best_iou:.6f}", ptype, pgene_status, str(best_lvl)
                ])

    records.sort(key=lambda x: (x[0], int(x[3])))
    out_gtf = outdir / f"{args.outfile_prefix}.gtf"

    with open(out_gtf, "w") as f:
        f.write("##gtf-version 2.2\n")
        for r in records: f.write("\t".join(r) + "\n")

    print(f"[DONE] GTF saved to {out_gtf}", file=sys.stderr)
    print("\n--- Overlap Level Summary ---", file=sys.stderr)
    for lvl in sorted(level_counts.keys()):
        s = "KNOWN" if lvl <= 3 else "NOVEL"
        print(f"Level {lvl} ({s}): {level_counts[lvl]} records", file=sys.stderr)

    out_metrics = outdir / f"{args.outfile_prefix}.metrics.tsv"
    with open(out_metrics, "w") as f:
        f.write("id\tchr\tstart\tend\tstrand\tlength\tiou\ttype\tpgene_status\tsupport_level\n")
        for r in metrics_rows:
            f.write("\t".join(r) + "\n")
    print(f"[DONE] Per-gene IoU metrics saved to {out_metrics}", file=sys.stderr)

if __name__ == "__main__":
    main()