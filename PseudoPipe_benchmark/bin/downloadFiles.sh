#!/bin/bash


# Function to determine the latest Ensembl release number
get_latest_release() {
    releases=$(wget -qO- ftp://ftp.ensembl.org/pub/ | grep -oP 'release-\K\d+' | sort -nr)
    latest_release=$(echo "$releases" | head -n 1)
    echo "$latest_release"
}

# Function to download genome sequence files
download_genome_files() {
    local base_url="$1"
    local species="$2"
    local release="$3"

    download_dir="${PWD}/dna"  # Use current directory for downloads
    mkdir -p "$download_dir"

    file_list=$(wget -qO- "${base_url}/dna/" | grep -oE '>[a-zA-Z0-9_.-]+\.fa\.gz<' | tr -d '><')

    for chrom in {1..22} X Y; do
        for type in dna dna_rm; do
            matching_files=$(echo "$file_list" | grep -E "${type}.*chromosome\.${chrom}[a-zA-Z]?.fa\.gz$")

            if [[ -z "$matching_files" ]]; then
                echo "No exact match for ${type}.chromosome.${chrom}. Checking primary_assembly variations..."
                matching_files=$(echo "$file_list" | grep -E "${type}\.primary_assembly\..*${chrom}[a-zA-Z]?.fa.gz$")
            fi

            if [[ -n "$matching_files" ]]; then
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
                echo "No matching file found for ${type}.chromosome.${chrom}."
            fi
        done
    done
}

# Function to download MySQL database files
download_mysql_files() {
    local species="$1"
    local release="$2"

    mysql_url="ftp://ftp.ensembl.org/pub/release-${release}/mysql"
    species_core=$(wget -qO- "${mysql_url}/" | grep -oP "${species}_core_${release}_\d+" | sort -u)

    if [[ -z "$species_core" ]]; then
        echo "No MySQL database directory found for $species in release-$release."
        return
    fi

    download_dir="${PWD}/mysql"  # Use current directory for downloads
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
    pep_download_dir="${PWD}/pep"  # Use current directory for downloads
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

# Lookup table for species and their base URLs
declare -A species_base_urls=(
    ["homo_sapiens"]="homo_sapiens"
    ["pan_troglodytes"]="pan_troglodytes"
    ["pan_paniscus"]="pan_paniscus"
    ["gorilla_gorilla"]="gorilla_gorilla"
    ["pongo_abelii"]="pongo_abelii"
    ["macaca_mulatta"]="macaca_mulatta"
    ["callithrix_jacchus"]="callithrix_jacchus"
    ["nomascus_leucogenys"]="nomascus_leucogenys"
)

latest_release=$(get_latest_release)
echo "Latest Ensembl release: $latest_release"

echo "Select a species from the list:"
for key in "${!species_base_urls[@]}"; do
    echo "- $key"
done

read -p "Enter species name (exact match required): " user_species

if [[ -v species_base_urls["$user_species"] ]]; then
    species_dir=${species_base_urls["$user_species"]}
    base_url="ftp://ftp.ensembl.org/pub/release-${latest_release}/fasta/${species_dir}"
    echo "Using base URL: $base_url"
    
    download_genome_files "$base_url" "$user_species" "$latest_release"
    download_mysql_files "$user_species" "$latest_release"
    download_pep_file "$base_url" "$user_species" "$latest_release"
else
    echo "Species not found in the lookup table. Please check the name."
    exit 1
fi

echo "Download process completed in: $PWD"

