#!/usr/bin/env bash

set -euo pipefail
shopt -s nullglob

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
reference_dir="${script_dir}/references"
output_dir="${script_dir}/data"
generator="${script_dir}/generate_metagenomic_sample.py"

mkdir -p "${reference_dir}" "${output_dir}"

# Download the Zymo gut reference genomes only when no local references exist.
reference_fastas=("${reference_dir}"/*.fasta)
if ((${#reference_fastas[@]} == 0)); then
    download_dir="$(mktemp -d)"
    trap 'rm -rf -- "${download_dir}"' EXIT
    archive="${download_dir}/D6331.refseq.zip"

    wget -O "${archive}" \
        https://s3.amazonaws.com/zymo-files/BioPool/D6331.refseq.zip
    unzip -q "${archive}" -d "${download_dir}"
    cp "${download_dir}"/D6331.refseq/genomes/*.fasta "${reference_dir}/"

    reference_fastas=("${reference_dir}"/*.fasta)
fi

ecoli_references=("${reference_dir}"/Escherichia_coli_*.fasta)
other_references=()
for reference in "${reference_fastas[@]}"; do
    if [[ "$(basename -- "${reference}")" != Escherichia_coli_*.fasta ]]; then
        other_references+=("${reference}")
    fi
done

if ((${#ecoli_references[@]} < 3)); then
    echo "At least 3 Escherichia_coli reference strains are required." >&2
    exit 1
fi
if ((${#other_references[@]} < 6)); then
    echo "At least 6 non-Escherichia_coli species are required." >&2
    exit 1
fi

# Each level independently samples its references. The increasing counts make
# the five datasets progressively harder while staying within 1-3 E. coli
# strains and 0-6 other species.
difficulty_names=(easy easy_medium medium medium_hard hard)
ecoli_counts=(1 1 2 2 3)
other_species_counts=(0 2 3 5 6)

for level_index in "${!difficulty_names[@]}"; do
    level=$((level_index + 1))
    difficulty="${difficulty_names[level_index]}"
    ecoli_count="${ecoli_counts[level_index]}"
    other_count="${other_species_counts[level_index]}"
    output_prefix="${output_dir}/dataset_${level}_${difficulty}"

    mapfile -t selected_ecoli < <(
        printf '%s\n' "${ecoli_references[@]}" | shuf -n "${ecoli_count}"
    )
    selected_other=()
    if ((other_count > 0)); then
        mapfile -t selected_other < <(
            printf '%s\n' "${other_references[@]}" | shuf -n "${other_count}"
        )
    fi
    selected_references=("${selected_ecoli[@]}" "${selected_other[@]}")

    echo "Generating dataset ${level}/5 (${difficulty}): ${ecoli_count} E. coli strain(s), ${other_count} other species"
    python3 "${generator}" "${selected_references[@]}" \
        --output-prefix "${output_prefix}" \
        --average-coverage 2 \
        --read-identity 30,3 \
        --badread-error-model pacbio2021 \
        --badread-qscore-model pacbio2021
done
