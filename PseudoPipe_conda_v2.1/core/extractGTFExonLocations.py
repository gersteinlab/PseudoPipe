#!/usr/bin/env python3

import sys
import os


def parse_gtf_attributes(attribute_string):
    """Parses the GTF attribute column into a dictionary."""
    attributes = {}
    for attr in attribute_string.strip().split(";"):
        attr = attr.strip()
        if attr:
            key_value = attr.split(" ", 1)
            if len(key_value) == 2:
                key, value = key_value
                attributes[key] = value.strip('"')  # Remove surrounding quotes
    return attributes

# Check if the correct number of arguments is provided
if len(sys.argv) != 2:
    print("Usage: python extractGTFExonLocations.py <GTF_FILE>")
    sys.exit(1)

# Input and output filenames
gtf_file = sys.argv[1]  
output_file = os.path.splitext(gtf_file)[0] + "_protein_coding_exons_positions.txt"  

# Extract exons from the GTF file
with open(gtf_file, "r") as infile, open(output_file, "w") as outfile:
    for line in infile:
        if line.startswith("#"):
            continue  # Skip header lines
        
        fields = line.strip().split("\t")
        if len(fields) < 9:
            continue  # Skip malformed lines
        
        if fields[2] == "exon" and 'gene_biotype "protein_coding"' in fields[8]:  # Check if the feature is an exon
            attributes = parse_gtf_attributes(fields[8])
            gene_id = attributes.get("gene_id", "NA")
            transcript_id = attributes.get("transcript_id", "NA")

            chromosome = fields[0]
            start = fields[3]  # Start position
            end = fields[4]    # End position

            outfile.write(f"{chromosome}\t{start}\t{end}\t{gene_id}\t{transcript_id}\n")  

print(f"Protein-coding exon positions extracted and saved to: {output_file}")

# Outputs an exons file for each chromosome 

gtf_base = os.path.splitext(gtf_file)[0]  # Get base filename without extension

# Dictionary to store file handles for each chromosome
file_handles = {}

with open(gtf_file, "r") as infile:
    for line in infile:
        if line.startswith("#"):
            continue  # Skip header lines
        
        fields = line.strip().split("\t")
        if fields[2] == "exon" and 'gene_biotype "protein_coding"' in fields[8]:  # Check if it's a protein-coding exon
            chromosome = fields[0]  # Chromosome name
            start = fields[3]  # Start position
            end = fields[4]  # End position

            # Define output file for this chromosome (same directory as GTF file)
            output_file = f"{gtf_base}_{chromosome}_exons.txt"

            # Open file if not already open
            if chromosome not in file_handles:
                file_handles[chromosome] = open(output_file, "w")

            # Write exon positions
            file_handles[chromosome].write(f"{start}\t{end}\n")

# Close all file handles
for handle in file_handles.values():
    handle.close()

print(f"Protein-coding exon positions extracted into separate files in the same directory as: {gtf_file}")
