#!/bin/bash -l
#SBATCH --job-name=atarva_merge
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/pl/active/dashnowlab/projects/1k_tr_paper/data/1000g-output/merged/atarva_merge.log
#SBATCH --error=/pl/active/dashnowlab/projects/1k_tr_paper/data/1000g-output/merged/atarva_merge.log

set -euo pipefail

VCF_LIST_FILE="${1:?VCF list file required}"
OUTPUT_DIR="${2:?Output directory required}"

REFERENCE="/pl/active/dashnowlab/data/ref-genomes/human_GRCh38_no_alt_analysis_set.fasta"
CATALOG="/pl/active/dashnowlab/software/ONT_PIPELINE/catalogs/TR_catalog.84_loci.20261124_223628.ATaRVa.bed.gz"
ATARVA_ENV="/projects/ealiyev@xsede.org/software/anaconda/envs/atarva-0.9.5"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

read_vcf_list() {
    local list_file="$1"
    local vcf_path

    if [[ ! -f "$list_file" || ! -r "$list_file" ]]; then
        printf 'Cannot read VCF list: %s\n' "$list_file" >&2
        return 1
    fi

    VCF_FILES=()
    while IFS= read -r vcf_path || [[ -n "$vcf_path" ]]; do
        [[ "$vcf_path" =~ ^[[:space:]]*$ ]] && continue
        VCF_FILES+=("$vcf_path")
    done < "$list_file"

    if (( ${#VCF_FILES[@]} == 0 )); then
        printf 'No VCF paths found in: %s\n' "$list_file" >&2
        return 1
    fi
}

read_vcf_list "$VCF_LIST_FILE"

module load miniforge
conda activate "$ATARVA_ENV"

mkdir -p "$OUTPUT_DIR"
OUTPUT_VCF="$OUTPUT_DIR/shaikh_merged_0_9_5.vcf"

atarva merge \
    -i "${VCF_FILES[@]}" \
    -r "$CATALOG" \
    -f "$REFERENCE" \
    -o "$OUTPUT_VCF" \
    -t "$THREADS"

echo "Done: $OUTPUT_VCF"