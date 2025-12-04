#!/usr/bin/env bash

# ------------------------------------------------------------
# ZSeeker Genome Processing Script
#
# This script processes a collection of compressed FASTA files
# (e.g., *.fna.gz, *.fa.gz) using the ZSeeker program.
#
# It runs sequentially, producing one output CSV per input file.
# Modify INPUT_DIR and OUTPUT_DIR as appropriate.
# ------------------------------------------------------------

set -euo pipefail

# -------------------------------
# User-defined paths
# -------------------------------
INPUT_DIR="path/to/fasta_files"          # Directory containing .fna.gz or .fa.gz
OUTPUT_DIR="path/to/zseeker_results"     # Directory for ZSeeker output CSVs
TEMP_DIR="path/to/temp_dir"              # Directory for temporary files

mkdir -p "${OUTPUT_DIR}"
mkdir -p "${TEMP_DIR}"

# -------------------------------
# Function to process a single genome
# -------------------------------
run_zseeker() {
    local genome_path="$1"
    local base_name
    base_name=$(basename "${genome_path}" | sed 's/\.[^.]*$//' | sed 's/\.gz$//')

    local tmp_fasta
    tmp_fasta=$(mktemp "${TEMP_DIR}/${base_name}.XXXXXX.fasta")

    local tmp_outdir
    tmp_outdir=$(mktemp -d "${TEMP_DIR}/${base_name}_out.XXXXXX")

    local final_csv="${OUTPUT_DIR}/${base_name}.zseeker.csv"

    # Skip if output already exists
    if [[ -f "${final_csv}" ]]; then
        echo "[SKIP] ${base_name}: output already present."
        rm -f "${tmp_fasta}"
        rm -rf "${tmp_outdir}"
        return
    fi

    echo "[RUN] Processing ${base_name}"

    # Decompress input FASTA
    gunzip -c "${genome_path}" > "${tmp_fasta}"

    # Run ZSeeker (single-threaded)
    ZSeeker --fasta "${tmp_fasta}" --output_dir "${tmp_outdir}" --n_jobs 1

    # Move main CSV result (assuming one CSV per genome)
    mv "${tmp_outdir}"/*.csv "${final_csv}"

    # Cleanup temporary files
    rm -f "${tmp_fasta}"
    rm -rf "${tmp_outdir}"

    echo "[DONE] ${base_name}"
}

# -------------------------------
# Main loop over all FASTA files
# -------------------------------
for file in "${INPUT_DIR}"/*.{fna,fa}.gz; do
    [[ -e "$file" ]] || continue
    run_zseeker "$file"
done

echo "All genomes processed successfully."
