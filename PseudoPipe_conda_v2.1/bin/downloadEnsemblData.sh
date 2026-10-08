#!/bin/bash
#
# downloadEnsemblData.sh
#
# Description
# -----------
# Downloads genome sequence (DNA), protein (PEP), and selected MySQL
# annotation files for a given species from the Ensembl FTP server.
#
# The script supports both numbered Ensembl releases (e.g. 110)
# and the latest "current" release. It automatically discovers
# the correct MySQL database directory for the selected species.
#
# Downloaded data are organized into subdirectories:
#   - dna/    : chromosome-level genome FASTA files (.fa.gz)
#   - pep/    : protein FASTA file (pep.all.fa.gz)
#   - mysql/  : core Ensembl MySQL tables and schema
#
# Only chromosome-level FASTA files (autosomes, X, Y) are downloaded.
#
# Inputs
# ------
# User is prompted for:
#   1. Species name (Latin, lowercase, underscore-separated)
#      Example: homo_sapiens, mus_musculus
#   2. Ensembl release number (e.g. 110) or "current"
#
# Outputs
# -------
# Creates the following directories in the current working directory:
#   ./dna/
#   ./pep/
#   ./mysql/
#
# Downloads files including:
#   DNA:
#     - dna_rm.*.fa.gz (repeat-masked chromosomes)
#     - dna.*.fa.gz    (unmasked chromosomes)
#
#   Protein:
#     - pep.all.fa.gz
#
#   MySQL:
#     - exon.txt.gz
#     - exon_transcript.txt.gz
#     - transcript.txt.gz
#     - translation.txt.gz
#     - seq_region.txt.gz
#     - <species_core>.sql.gz
#
# Requirements
# ------------
# - bash
# - wget
# - grep, tr, sort (standard Unix tools)
# - Internet access to https://ftp.ensembl.org
#
# Usage
# -----
# Run interactively:
#
#   bash download_ensembl_data.sh
#
# Example session:
#
#   Enter species Latin name: homo_sapiens
#   Enter release number: 110
#
# Notes
# -----
# - Existing files are not re-downloaded.
# - The script validates species existence before downloading.
# - For "current" release, the MySQL directory is discovered dynamically.

# Function to download genome sequence files
download_genome_files() {
    local base_url="$1"
    local species="$2"
    local release="$3"

    download_dir="${inputDir}/dna"  # Use input directory for downloads
    mkdir -p "$download_dir"

    file_list=$(wget -qO- "${base_url}/dna/" | grep -oE '>[a-zA-Z0-9_.-]+\.fa\.gz<' | tr -d '><')

    # Redirect all stdout (1) and stderr (2) to the log file
    LOG_FILE="${inputDir}/download_report.log"
    exec > >(tee -a "$LOG_FILE") 2>&1

    # Download dna_rm files that end with numbers, X, or Y
    dna_rm_type="dna_rm"
    matching_files=$(echo "$file_list" | grep -E "${dna_rm_type}\..*\.fa\.gz$" | grep -E "(chromosome\.[0-9XY]+[a-zA-Z]?\.fa\.gz|chr[0-9XY]+[a-zA-Z]?\.fa\.gz)")
    
    if [[ -n "$matching_files" ]]; then
        echo "Found $(echo "$matching_files" | wc -l) chromosome files for dna_rm_type: $dna_rm_type"
        
        while IFS= read -r file_to_download; do
            url="${base_url}/dna/${file_to_download}"
            destination="${download_dir}/${file_to_download}"

            if [[ ! -f "$destination" ]]; then
                echo "Downloading: $url"
                wget -nc -O "$destination" "$url"
            else
                echo "File already exists: $destination (Skipping)"
            fi
        done <<< "$matching_files"
    else
        echo "No matching chromosome files found for dna_rm_type: $dna_rm_type"
        echo "Available files:"
        echo "$file_list" | grep -E "${dna_rm_type}\..*\.fa\.gz$"
    fi

    # Download dna files that end with numbers, X, or Y
    dna_type="dna"
    matching_files=$(echo "$file_list" | grep -E "${dna_type}\..*\.fa\.gz$" | grep -E "(chromosome\.[0-9XY]+[a-zA-Z]?\.fa\.gz|chr[0-9XY]+[a-zA-Z]?\.fa\.gz)")
    
    if [[ -n "$matching_files" ]]; then
        echo "Found $(echo "$matching_files" | wc -l) chromosome files for dna_type: $dna_type"
        
        while IFS= read -r file_to_download; do
            url="${base_url}/dna/${file_to_download}"
            destination="${download_dir}/${file_to_download}"

            if [[ ! -f "$destination" ]]; then
                echo "Downloading: $url"
                wget -nc -O "$destination" "$url"
            else
                echo "File already exists: $destination (Skipping)"
            fi
        done <<< "$matching_files"
    else
        echo "No matching chromosome files found for dna_type: $dna_type"
        echo "Available files:"
        echo "$file_list" | grep -E "${dna_type}\..*\.fa\.gz$"
    fi
}

# Function to find MySQL directory for a species
find_mysql_directory() {
    local mysql_url="$1"
    local species="$2"
    
    # Look for directories matching the pattern: species_core_* (for current release)
    wget -qO- "${mysql_url}/" | grep -oP "${species}_core_\d+_\d+" | head -n 1
}

# Function to download MySQL database files
download_mysql_files() {
    local species="$1"
    local release="$2"

    if [[ "$release" == "current" ]]; then
        mysql_url="https://ftp.ensembl.org/pub/current/mysql"
        # For current release, we need to discover the directory name
        species_core=$(find_mysql_directory "$mysql_url" "$species")
    else
        mysql_url="https://ftp.ensembl.org/pub/release-${release}/mysql"
        # For numbered releases, we can construct the pattern
        species_core=$(wget -qO- "${mysql_url}/" | grep -oP "${species}_core_${release}_\d+" | sort -u | head -n 1)
    fi

    if [[ -z "$species_core" ]]; then
        echo "No MySQL database directory found for $species in release $release."
        return
    fi

    echo "Found MySQL directory: $species_core"

    download_dir="${inputDir}/mysql"  # Use current directory for downloads
    mkdir -p "$download_dir"

    files=("exon_transcript.txt.gz" "exon.txt.gz" "${species_core}.sql.gz"
           "seq_region.txt.gz" "transcript.txt.gz" "translation.txt.gz")

    for file in "${files[@]}"; do
        url="${mysql_url}/${species_core}/${file}"
        destination="${download_dir}/${file}"

        if [[ ! -f "$destination" ]]; then
            echo "Downloading: $url"
            wget -nc -O "$destination" "$url"
        else
            echo "File already exists: $destination (Skipping)"
        fi
    done
}

# Function to download the PEP file
download_pep_file() {
    local base_url="$1"
    local species="$2"
    local release="$3"

    pep_url="${base_url}/pep/"
    pep_download_dir="${inputDir}/pep"  # Use current directory for downloads
    mkdir -p "$pep_download_dir"

    file_list=$(wget -qO- "${pep_url}" | grep -oE '>[a-zA-Z0-9_.-]+\.fa\.gz<' | tr -d '><')

    matching_file=$(echo "$file_list" | grep -E "pep\.all\.fa\.gz")

    if [[ -n "$matching_file" ]]; then
        url="${pep_url}${matching_file}"
        destination="${pep_download_dir}/${matching_file}"

        if [[ ! -f "$destination" ]]; then
            echo "Downloading PEP file: $url"
            wget -nc -O "$destination" "$url"
        else
            echo "PEP file already exists: $destination (Skipping)"
        fi
    else
        echo "No PEP file found for $species."
    fi
}

# Function to download the GTF annotation file
download_gtf_file() {
    local species="$1"
    local release="$2"

    if [[ "$release" == "current" ]]; then
        gtf_url="https://ftp.ensembl.org/pub/current_gtf/${species}/"
    else
        gtf_url="https://ftp.ensembl.org/pub/release-${release}/gtf/${species}/"
    fi

    download_dir="${inputDir}/gff"  # Use input directory for downloads
    mkdir -p "$download_dir"

    file_list=$(wget -qO- "${gtf_url}" | grep -oE '>[a-zA-Z0-9_.-]+\.gtf\.gz<' | tr -d '><')

    # Prefer the chromosome-only GTF; fall back to the main GTF
    matching_file=$(echo "$file_list" | grep -E '\.[0-9]+\.chr\.gtf\.gz$' | head -n 1)
    if [[ -z "$matching_file" ]]; then
        matching_file=$(echo "$file_list" | grep -E '\.[0-9]+\.gtf\.gz$' | head -n 1)
    fi

    if [[ -z "$matching_file" ]]; then
        echo "No GTF annotation file found for $species in release $release."
        return
    fi

    url="${gtf_url}${matching_file}"
    destination="${download_dir}/${matching_file}"

    if [[ ! -f "$destination" ]]; then
        echo "Downloading GTF file: $url"
        wget -nc -O "$destination" "$url"
    else
        echo "GTF file already exists: $destination (Skipping)"
    fi
}

# Function to download the PEP file
download_pep_file() {
    local base_url="$1"
    local species="$2"
    local release="$3"

    pep_url="${base_url}/pep/"
    pep_download_dir="${inputDir}/pep"  # Use current directory for downloads
    mkdir -p "$pep_download_dir"

    file_list=$(wget -qO- "${pep_url}" | grep -oE '>[a-zA-Z0-9_.-]+\.fa\.gz<' | tr -d '><')

    matching_file=$(echo "$file_list" | grep -E "pep\.all\.fa\.gz")

    if [[ -n "$matching_file" ]]; then
        url="${pep_url}${matching_file}"
        destination="${pep_download_dir}/${matching_file}"

        if [[ ! -f "$destination" ]]; then
            echo "Downloading PEP file: $url"
            wget -nc -O "$destination" "$url"
        else
            echo "PEP file already exists: $destination (Skipping)"
        fi
    else
        echo "No PEP file found for $species."
    fi
}

# Ask user for species name
read -p "Enter species Latin name (exact match required, e.g., homo_sapiens, mus_musculus): " user_species

# Ask user for release number or use "current"
read -p "Enter release number (or type 'current' for the latest release): " user_release

# Ask which annotation to fetch. A GTF works for any Ensembl species and is the
# smaller download; the MySQL dump tables are what older releases of this
# pipeline consumed. processEnsemblFiles.sh accepts either.
read -p "Annotation format - gff (one GTF file) or mysql (Ensembl dump tables) [gff]: " user_annotation
user_annotation=${user_annotation:-gff}
case "$user_annotation" in
    gff|gtf|GFF|GTF)     user_annotation=gff ;;
    mysql|MySQL|MYSQL)   user_annotation=mysql ;;
    *) echo "Error: annotation format must be 'gff' or 'mysql'"; exit 1 ;;
esac

# Handle release selection
if [[ "$user_release" == "current" || "$user_release" == "Current" ]]; then
    release="current"
    base_url="https://ftp.ensembl.org/pub/current_fasta/${user_species}"
else
    # Validate that the input is a number
    if ! [[ "$user_release" =~ ^[0-9]+$ ]]; then
        echo "Error: Release number must be a number or 'current'"
        exit 1
    fi
    release="$user_release"
    base_url="https://ftp.ensembl.org/pub/release-${release}/fasta/${user_species}"
fi

echo "Using base URL: $base_url"

# Test if the species directory exists
if ! wget -q --spider "${base_url}/"; then
    echo "Error: Species '$user_species' not found in Ensembl $release"
    echo "Please check the species name and ensure it exists in the specified release."
    exit 1
fi

# Download files
download_genome_files "$base_url" "$user_species" "$release"
if [ "$user_annotation" = "gff" ]; then
    download_gtf_file "$user_species" "$release"
else
    download_mysql_files "$user_species" "$release"
fi
download_pep_file "$base_url" "$user_species" "$release"


echo "Download process completed in: $inputDir"
echo "Log of downloads found at: $LOG_FILE"
