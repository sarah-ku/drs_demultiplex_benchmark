#!/usr/bin/env bash
# Basecalling for the DRS barcode-demultiplexer benchmark.
#
# Dorado 2.0.1 (build 2.0.1+bf630305), RNA004 SUP base model v6.0.0, with m6A-DRACH
# modification calling and poly-A tail estimation. Produces one unaligned BAM per
# flowcell carrying MM/ML modification tags, the `pt` poly-A tag, and the `qs` mean
# quality-score tag consumed downstream by the master-table pipeline.
#
# Usage:
#   basecall.sh <pod5_dir> <output.bam>
#
# Per-flowcell pod5 inputs (raw run folders; the authoritative path for each is in that
# BAM's @PG "CL:" line — `samtools view -H <bam> | grep PN:dorado`):
#   FC1  raw/202603-barcodingproject/day1_flowcell1/20260318_1415_MN37929_FBF11378_59314ef5/pod5
#   FC2  raw/202603-barcodingproject/day1_flowcell2/<run_folder>/pod5
#   FC3  raw/20260324-barcodingexperiment/day2_flowcell1/20260324_1228_MN37929_FBF12074_1364ec62/pod5
#   FC4  raw/20260324-barcodingexperiment/day2_flowcell2/20260324_1407_MD-106434_FBF11321_09a22aac/pod5
#
# GPU: Dorado auto-selects a CUDA device. A SUP + mods + poly-A job uses ~60 GB of GPU
# memory, so run one flowcell per GPU (concurrent jobs on a single GPU will OOM).
set -euo pipefail

DORADO=${DORADO:-dorado}                            # Dorado 2.0.1 binary (on PATH, or export DORADO=/path/to/dorado)
MODEL="rna004_sup@v6.0.0"                            # RNA004 SUP base model, v6.0.0
MODS_MODEL="${MODS_MODEL:-models/rna004_sup@v6.0.0_m6A_DRACH@v1}"   # m6A-DRACH modified-bases model (download separately)

[[ $# -eq 2 ]] || { echo "Usage: $0 <pod5_dir> <output.bam>" >&2; exit 1; }
POD5_DIR="$1"; OUT_BAM="$2"

"$DORADO" basecaller "$MODEL" \
    --modified-bases-models "$MODS_MODEL" \
    --estimate-poly-a \
    --recursive \
    "$POD5_DIR" > "$OUT_BAM"
