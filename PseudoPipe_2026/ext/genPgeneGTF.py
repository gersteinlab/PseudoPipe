#!/usr/bin/env python3
"""
Generate PseudoPipe GTF with parent protein / transcript / gene IDs
using the legacy *.all.gff filtering logic to mimic genPgeneResult.sh.
Coordinates: 1-based, inclusive
"""

import argparse
import pathlib
import csv
import sys
import urllib.request
import urllib.parse

# ------------------------------------------------------------
# BioMart utilities
# ------------------------------------------------------------

def biomart_query_xml(dataset):
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1">
  <Dataset name="{dataset}" interface="default">
    <Attribute name="ensembl_peptide_id"/>
    <Attribute name="ensembl_transcript_id"/>
    <Attribute name="ensembl_gene_id"/>
  </Dataset>
</Query>
"""

def fetch_biomart_mapping(dataset, cache_path):
    print(f"[INFO] Fetching BioMart mapping for {dataset}", file=sys.stderr)
    xml = biomart_query_xml(dataset).encode("utf-8")
    params = urllib.parse.urlencode({"query": xml}).encode("utf-8")
    url = "https://www.ensembl.org/biomart/martservice"
    with urllib.request.urlopen(url, params) as r, open(cache_path, "w") as out:
        out.write(r.read().decode("utf-8"))
    print(f"[INFO] BioMart mapping cached at {cache_path}", file=sys.stderr)

def load_mapping(tsv_path):
    prot2trans = {}
    trans2gene = {}
    with open(tsv_path) as f:
        for row in csv.reader(f, delimiter="\t"):
            if len(row) != 3:
                continue
            prot, trans, gene = row
            prot = prot.split(".")[0]  # remove version suffix to match *.all.gff IDs
            prot2trans[prot] = trans
            trans2gene[trans] = gene
    return prot2trans, trans2gene

# ------------------------------------------------------------
# GTF writer
# ------------------------------------------------------------

def write_gtf(out_path, records):
    with open(out_path, "w") as out:
        out.write("##gtf-version 2.2\n")
        for r in records:
            out.write("\t".join(r) + "\n")

# ------------------------------------------------------------
# Legacy type inference (mimic original *.all.gff shell script)
# ------------------------------------------------------------

def infer_type_from_all_gff_row(row):
    """Mimics sed replacements from genPgeneResult.sh"""
    last_field = row[-1]
    if last_field == "FP":
        return "FRAG"
    return last_field

# ------------------------------------------------------------
# *.all.gff filtering logic
# ------------------------------------------------------------

def process_all_gff(gff_path):
    """Yield filtered rows from *.all.gff"""
    with open(gff_path) as f:
        next(f)  # skip header
        for line in f:
            row = line.rstrip("\n").split("\t")
            try:
                # keep columns 1,5-8,14-21,29 (1-based -> 0-based)
                selected = [
                    row[0],
                    row[4], row[5], row[6], row[7],
                    *row[13:21],
                    row[28]
                ]
            except IndexError:
                continue
            if any("GENE" in f for f in selected):
                continue
            selected[-1] = infer_type_from_all_gff_row(selected)
            yield selected

# ------------------------------------------------------------
# Main
# ------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir", help="ppipe_output/<species> directory")
    ap.add_argument("outfile_prefix", help="Output file prefix")
    ap.add_argument("--dataset", default="hsapiens_gene_ensembl")
    ap.add_argument("--cache", default="ensp_to_enst_ensg.tsv")
    args = ap.parse_args()

    outdir = pathlib.Path(args.outdir).resolve()
    cache = outdir / args.cache

    if not cache.exists():
        fetch_biomart_mapping(args.dataset, cache)

    prot2trans, trans2gene = load_mapping(cache)

    records = []
    parsed = 0

    header = ["#chr","start","end","strand","query",
              "numOfIns","numOfDels","numOfShifts","numOfStops",
              "expect","ident","polya","type"]

    # loop over plus/minus
    for strand in ["plus", "minus"]:
        gff_dir = outdir / "pgenes" / strand / "pgenes"
        for gff_file in gff_dir.glob("*.all.gff"):
            for row in process_all_gff(gff_file):
                chr_ = "chr" + row[0]
                start, end, strand_sym = row[1], row[2], row[3]
                parent_protein = row[4].split(".")[0]
                ptype = row[-1]

                # change type names
                if ptype == "DUP":
                    ptype = "UNPROCESSED"
                elif ptype == "PSSD" or "PSSD1" or "PSSD2":
                    ptype = "PROCESSED"

                parent_trans = prot2trans.get(parent_protein, ".")
                parent_gene = trans2gene.get(parent_trans, ".")

                attrs = [
                    f'transcript_id "{parent_protein}"',
                    f'transcript_type "{ptype}"',
                    f'parent_protein_id "{parent_protein}"',
                    f'parent_transcript_id "{parent_trans}"',
                    f'parent_gene_id "{parent_gene}"',
                ]

                records.append([
                    chr_,
                    "PseudoPipe",
                    "pseudogene",
                    start,
                    end,
                    ".",
                    strand_sym,
                    ".",
                    "; ".join(attrs) + ";"
                ])
                parsed += 1

    print(f"[INFO] Parsed {parsed} pseudogene records", file=sys.stderr)
    records.sort(key=lambda r: (r[0], int(r[3])))
    out_gtf = outdir / f"{args.outfile_prefix}.gtf"
    write_gtf(out_gtf, records)
    print(f"[DONE] GTF written to {out_gtf}", file=sys.stderr)

if __name__ == "__main__":
    main()
