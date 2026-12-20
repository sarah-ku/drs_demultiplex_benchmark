#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  align_drs_bam.sh <input_unaligned.bam> <reference.fa|reference.mmi> <output_prefix> [align_threads] [sort_threads]

Example:
  align_drs_bam.sh \
    basecalled/day2_flowcell1_m6A_drach_gpu0test.bam \
    ref/combined/combined.mmi \
    ref/alignments/day2_flowcell1_combined \
    16 \
    8

Inputs:
  <input_unaligned.bam>   Unaligned Dorado BAM
  <reference.fa|reference.mmi>          Genome or combined genome/IVT FASTA
  <output_prefix>         Output prefix

Outputs:
  <output_prefix>.sorted.bam
  <output_prefix>.sorted.bam.bai
  <output_prefix>.flagstat.txt
  <output_prefix>.align.log
  <output_prefix>.mapping.tsv (if extract_mapping_table.sh exists)
EOF
}

die() {
    echo "Error: $*" >&2
    exit 1
}

check_cmd() {
    command -v "$1" >/dev/null 2>&1 || die "Required command not found: $1"
}

if [[ $# -lt 3 || $# -gt 5 ]]; then
    usage
    exit 1
fi

INPUT_BAM="$1"
REFERENCE="$2"
OUT_PREFIX="$3"
ALIGN_THREADS="${4:-16}"
SORT_THREADS="${5:-8}"

OUT_BAM="${OUT_PREFIX}.sorted.bam"
OUT_FLAGSTAT="${OUT_PREFIX}.flagstat.txt"
OUT_MAPPING="${OUT_PREFIX}.mapping.tsv"
OUT_LOG="${OUT_PREFIX}.align.log"

TMP_BAM="${OUT_BAM}.tmp.$$"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAPPING_SCRIPT="${SCRIPT_DIR}/extract_mapping_table.sh"

[[ -f "$INPUT_BAM" ]] || die "Input BAM not found: $INPUT_BAM"
[[ -f "$REFERENCE" ]] || die "Reference file not found: $REFERENCE"

[[ "$ALIGN_THREADS" =~ ^[0-9]+$ ]] || die "align_threads must be an integer"
[[ "$SORT_THREADS" =~ ^[0-9]+$ ]] || die "sort_threads must be an integer"

check_cmd samtools
check_cmd minimap2

mkdir -p "$(dirname "$OUT_PREFIX")"

cleanup() {
    rm -f "$TMP_BAM"
}
trap cleanup EXIT

{
    echo "=== DRS BAM alignment run ==="
    echo "Input BAM:      $INPUT_BAM"
    echo "Reference:   $REFERENCE"
    echo "Output prefix:  $OUT_PREFIX"
    echo "Align threads:  $ALIGN_THREADS"
    echo "Sort threads:   $SORT_THREADS"
    echo "Start:          $(date)"
    echo

    echo "[1/5] Aligning (fastq -> minimap2 -> sort)"
    samtools fastq "$INPUT_BAM" | \
        minimap2 -t "$ALIGN_THREADS" -ax splice -uf -k14 --secondary=no "$REFERENCE" - | \
        samtools sort -@ "$SORT_THREADS" -o "$TMP_BAM"

    echo "[2/5] Checking BAM integrity"
    samtools quickcheck "$TMP_BAM"

    echo "[3/5] Finalizing BAM"
    mv "$TMP_BAM" "$OUT_BAM"

    echo "[4/5] Indexing"
    samtools index "$OUT_BAM"

    echo "[5/5] Flagstat"
    samtools flagstat "$OUT_BAM" > "$OUT_FLAGSTAT"

    if [[ -f "$MAPPING_SCRIPT" ]]; then
        echo "[extra] Extracting mapping table"
        bash "$MAPPING_SCRIPT" "$OUT_BAM" "$OUT_MAPPING"
    else
        echo "[extra] No mapping script found, skipping"
    fi

    echo
    echo "Done: $(date)"
    echo "Output BAM: $OUT_BAM"
    echo "Index:      ${OUT_BAM}.bai"
    echo "Flagstat:   $OUT_FLAGSTAT"
    [[ -f "$OUT_MAPPING" ]] && echo "Mapping:    $OUT_MAPPING"

} 2>&1 | tee "$OUT_LOG"
