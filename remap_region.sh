#!/usr/bin/env bash
# Extract a region from a remote BAM, remap its reads to NG_006669.1 (ABO RefSeqGene).
set -euo pipefail

usage() {
    echo "Usage: $0 --remote_bam URL --sample_ID ID --genomic_coordinates CHR:START-END --region_name NAME" >&2
    exit 1
}

REMOTE_BAM=""
SAMPLE_ID=""
GENOMIC_COORDS=""
REGION_NAME=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --remote_bam)          REMOTE_BAM="${2:-}";     shift 2 ;;
        --sample_ID)           SAMPLE_ID="${2:-}";      shift 2 ;;
        --genomic_coordinates) GENOMIC_COORDS="${2:-}"; shift 2 ;;
        --region_name)         REGION_NAME="${2:-}";    shift 2 ;;
        -h|--help)             usage ;;
        *) echo "Unknown argument: $1" >&2; usage ;;
    esac
done

[[ -z "$REMOTE_BAM" || -z "$SAMPLE_ID" || -z "$GENOMIC_COORDS" || -z "$REGION_NAME" ]] && usage

REF="NG_006669.1.fa"
FINAL_BAM="${REGION_NAME}_${SAMPLE_ID}_remapped_to_NG_006669.1.bam"

cleanup() {
    rm -f temp_region.bam temp_region.fasta temp_align.sam
}
trap cleanup EXIT

if [[ ! -f "$REF" ]]; then
    echo "Error: reference $REF not found in $(pwd)" >&2
    exit 1
fi
if [[ ! -f "$REF.bwt" ]]; then
    echo "BWA index missing, building it..."
    bwa index "$REF"
fi

echo "[1/5] Extracting $GENOMIC_COORDS from remote BAM"
samtools view -b "$REMOTE_BAM" "$GENOMIC_COORDS" > temp_region.bam

echo "[2/5] Converting to FASTA (keeping HP/PS tags)"
samtools fasta -T HP,PS temp_region.bam > temp_region.fasta

echo "[3/5] Mapping to $REF"
bwa mem -C -x pacbio "$REF" temp_region.fasta > temp_align.sam

echo "[4/5] Sorting"
samtools view -bS temp_align.sam | samtools sort -o "$FINAL_BAM"

echo "[5/5] Indexing"
samtools index "$FINAL_BAM"

echo "Final BAM:   $(pwd)/$FINAL_BAM"
echo "BAM index:   $(pwd)/$FINAL_BAM.bai"
