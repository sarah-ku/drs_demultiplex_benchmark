#!/usr/bin/env bash
set -euo pipefail

# --- usage ---
if [[ $# -lt 3 ]]; then
    echo "Usage: $0 /path/to/pod5_dir output_dir_name model_name"
    echo "Example: $0 raw/.../pod5 flowcell1_warpdemux_WDX10 WDX10_rna004_v1_0"
    exit 1
fi

INPUT_DIR="$1"
RUN_NAME="$2"
MODEL="$3"

# --- project structure ---
PROJECT="${PROJECT:?set PROJECT to the folder that holds the run}"
OUTDIR="$PROJECT/barcoded/$RUN_NAME"
TOOLS="$PROJECT/tools"

NCORES=8

# --- setup ---
mkdir -p "$OUTDIR"

module load anaconda3/2024.10-py3.12.7
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate WDX

export LD_PRELOAD="$CONDA_PREFIX/lib/libstdc++.so.6"

export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# --- logging ---
echo "=== WarpDemuX run ==="
echo "Input: $INPUT_DIR"
echo "Output: $OUTDIR"
echo "Model: $MODEL"
echo "Threads: $NCORES"
echo "Start: $(date)"

# --- run ---
warpdemux demux \
    -i "$INPUT_DIR" \
    -o "$OUTDIR" \
    -m "$MODEL" \
    -j "$NCORES" \
    --save_boundaries true \
    > "$OUTDIR/run.log" 2>&1

# --- done ---
echo "Finished: $(date)"
echo "Log: $OUTDIR/run.log"
