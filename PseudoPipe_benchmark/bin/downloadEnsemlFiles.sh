#!/bin/bash

# Validate input arguments
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <species_name> <output_directory>"
    echo "Example: $0 \"Homo sapiens\" /path/to/output"
    exit 1
fi

species_name="$1"
output_dir="$2"

# Format species name
formatted_species=$(echo "$species_name" | tr '[:upper:]' '[:lower:]' | tr ' ' '_')

# Debugging: Output species
echo "Formatted Species Name: $formatted_species"

# Create output directories
dna_output_dir="${output_dir}/dna"
pep_output_dir="${output_dir}/pep"
mkdir -p "$dna_output_dir" "$pep_output_dir"

# Get the latest Ensembl release
ensembl_base_url="https://ftp.ensembl.org/pub/"
latest_release=$(curl -s "$ensembl_base_url" | grep -oP 'release-\d+' | sort -Vr | head -n 1 | grep -oP '\d+')
echo "Latest Ensembl release: $latest_release"

# Base URLs for DNA and peptide files
dna_base_url="${ensembl_base_url}release-${latest_release}/fasta/${formatted_species}/dna/"
pep_base_url="${ensembl_base_url}release-${latest_release}/fasta/${formatted_species}/pep/"

# Function to download files
download_files() {
    local base_url=$1
    local output_dir=$2
    local pattern=$3

    echo "Fetching file list from ${base_url}..."
    file_list=$(curl -s "$base_url" | grep -oP '(?<=href=")[^"]*\.fa\.gz')

    if [ -z "$file_list" ]; then
        echo "No files found at ${base_url}."
        return
    fi

    echo "Available files:"
    echo "$file_list"

    # Match and download files based on the provided pattern
    file=$(echo "$file_list" | grep -E "$pattern")
    if [ -n "$file" ]; then
        file_url="${base_url}${file}"
        echo "Downloading $file_url..."
        curl -o "${output_dir}/${file}" "$file_url" || echo "Failed to download: $file_url"
    else
        echo "No match for pattern: $pattern"
    fi
}

# Download DNA files
for i in {1..22} X Y MT; do
    download_files "$dna_base_url" "$dna_output_dir" "${formatted_species}.*dna.chromosome\.${i}\.fa\.gz"
    download_files "$dna_base_url" "$dna_output_dir" "${formatted_species}.*dna_rm.chromosome\.${i}\.fa\.gz"
done

# Download additional files (if needed, exclude sm files)
download_files "$dna_base_url" "$dna_output_dir" "${formatted_species}.*dna.nonchromosomal\.fa\.gz"
download_files "$dna_base_url" "$dna_output_dir" "${formatted_species}.*dna.toplevel\.fa\.gz"

# Download peptide file
download_files "$pep_base_url" "$pep_output_dir" "${formatted_species}.*pep\.all\.fa\.gz"

echo "Download process completed."

