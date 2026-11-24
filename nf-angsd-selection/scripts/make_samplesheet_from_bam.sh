#!/usr/bin/env bash

################################################################################
# Create a samplesheet.csv from BAM files across multiple regions/locations
#
# AUTHOR: Malin Pinsky with Gemini assistance.
#
# DESCRIPTION:
#   Scans historic and modern BAM directories and generates a CSV samplesheet
#   with one row per BAM file. Extracts sample, population, era, and sets region
#   information from BAM filenames matching any location in LOCATION_NAME.
################################################################################

set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd "${script_dir}/.." && pwd)"

# ==============================================================================
# USER PARAMETERS
# ==============================================================================
SPECIES_PREFIX="Pbb" # species prefix for BAM files (e.g., Pba for Pomacentrus brachialis).
LOCATION_NAME="Gal|Ver"  # Pipe-separated (|-separated) regex string for locations
REGION_NAME="PGal"          # User-specified region name for the region output column

HIST_BAM_DIR="/archive/carpenterlab/pire/mpinsky/pire_parupeneus_barberinus_lcwgs_nf/nf-trim-generode/results/large_data/bam_rescaled" # location of historic BAM files (e.g., from nf-trim-generode pipeline)
MOD_BAM_DIR="/archive/carpenterlab/pire/mpinsky/pire_parupeneus_barberinus_lcwgs_nf/nf-trim-generode/results/large_data/bam" # location of modern BAM files (e.g., from nf-trim-generode pipeline)

OUT_CSV="/archive/carpenterlab/pire/mpinsky/pire_parupeneus_barberinus_lcwgs_nf/nf-angsd-selection/inputfiles/samplesheet.csv"
# ==============================================================================

mkdir -p "$(dirname "${OUT_CSV}")"

tmp_csv="$(mktemp)"
trap 'rm -f "${tmp_csv}"' EXIT

printf 'sample,bam,pop,era,region\n' > "${tmp_csv}"

# Regex pattern matching ${SPECIES_PREFIX}[A|C](${LOCATION_NAME})[0-9]+
sample_pattern="^(${SPECIES_PREFIX}([AC])(${LOCATION_NAME})[0-9]+).*\.bam$"

process_bam_dir() {
    local dir="$1"
    local scan_mode="$2" # "historic" or "modern"

    if [[ ! -d "${dir}" ]]; then
        echo "WARNING: Directory not found, skipping: ${dir}" >&2
        return
    fi

    while IFS= read -r bam_path; do
        [[ -z "${bam_path}" ]] && continue
        bam_file="$(basename "${bam_path}")"

        if [[ "${bam_file}" =~ ${sample_pattern} ]]; then
            sample="${BASH_REMATCH[1]}"    # Full ID: e.g., CviAGal001
            era_code="${BASH_REMATCH[2]}"  # 'A' (historic) or 'C' (modern)
            loc="${BASH_REMATCH[3]}"       # Matched location string: e.g., Gal, Mta, or Ver

            pop="${loc}"
            region="${REGION_NAME}"                   # User-specified region: e.g., Bali

            # Filter logic per directory type
            if [[ "${era_code}" == "A" ]]; then
                # Ignore historical samples if encountered in modern directory
                if [[ "${scan_mode}" == "modern" ]]; then
                    continue
                fi
                era="historic"
            elif [[ "${era_code}" == "C" ]]; then
                era="modern"
            else
                continue
            fi

            printf '%s,%s,%s,%s,%s\n' "${sample}" "${bam_path}" "${pop}" "${era}" "${region}" >> "${tmp_csv}"
        else
            echo "WARNING: Skipping unrecognized BAM filename pattern: ${bam_file}" >&2
        fi
    done < <(find "${dir}" -maxdepth 1 -type f -name '*.bam' | sort)
}

# Process both directories
process_bam_dir "${HIST_BAM_DIR}" "historic"
process_bam_dir "${MOD_BAM_DIR}" "modern"

mv "${tmp_csv}" "${OUT_CSV}"

echo "Wrote samplesheet: ${OUT_CSV}"