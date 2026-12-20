#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: run_seqtagger.sh input_dir run_name [gpu_id] [threads] [model_name]

Examples:
  run_seqtagger.sh raw/.../pod5 flowcell2_seqtagger_b96
  run_seqtagger.sh raw/.../pod5 flowcell2_seqtagger_b96 0 6 b96_RNA004
EOF
}

die() {
    echo "Error: $*" >&2
    exit 1
}

if [[ $# -lt 2 || $# -gt 5 ]]; then
    usage
    exit 1
fi

PROJECT="${PROJECT:?set PROJECT to the folder that holds the run}"

INPUT_DIR="$1"
RUN_NAME="$2"
GPU_ID="${3:-0}"
THREADS="${4:-6}"
MODEL_NAME="${5:-b96_RNA004}"

if [[ "$INPUT_DIR" != /* ]]; then
    INPUT_DIR="$PROJECT/$INPUT_DIR"
fi

IMAGE="$PROJECT/tools/containers/seqtagger.sif"
HOST_OUTDIR="$PROJECT/barcoded/$RUN_NAME"
HOST_MPLDIR="$HOST_OUTDIR/.mplconfig"
MODEL="/opt/app/models/${MODEL_NAME}"

mkdir -p "$HOST_OUTDIR" "$HOST_MPLDIR"

[[ -d "$INPUT_DIR" ]] || die "Input directory not found: $INPUT_DIR"
[[ -f "$IMAGE" ]] || die "Container image not found: $IMAGE"
[[ "$THREADS" =~ ^[0-9]+$ ]] || die "threads must be an integer"
[[ "$GPU_ID" =~ ^[0-9]+$ ]] || die "gpu_id must be an integer"

module load apptainer/1.4.0-rc

# Check requested model exists inside container
apptainer exec "$IMAGE" test -d "$MODEL" || die "Model not found inside container: $MODEL"

export CUDA_VISIBLE_DEVICES="$GPU_ID"
export APPTAINERENV_MPLCONFIGDIR="/data/barcoded/$RUN_NAME/.mplconfig"

# Convert host paths to container-visible paths
CONTAINER_INPUT_DIR="${INPUT_DIR/$PROJECT/\/data}"
CONTAINER_OUTDIR="/data/barcoded/$RUN_NAME"

# Refuse to run if previous demux output already exists
if compgen -G "$HOST_OUTDIR/*.demux.tsv.gz" > /dev/null; then
    die "Existing demux output found in $HOST_OUTDIR; remove old outputs or use a new run_name."
fi

{
    echo "=== SeqTagger run ==="
    echo "Input (host):       $INPUT_DIR"
    echo "Input (container):  $CONTAINER_INPUT_DIR"
    echo "Output (host):      $HOST_OUTDIR"
    echo "Output (container): $CONTAINER_OUTDIR"
    echo "Image:              $IMAGE"
    echo "Model name:         $MODEL_NAME"
    echo "Model path:         $MODEL"
    echo "GPU:                $CUDA_VISIBLE_DEVICES"
    echo "Threads:            $THREADS"
    echo "Start:              $(date)"

    apptainer exec --nv \
        --bind "$PROJECT":/data \
        "$IMAGE" \
        /opt/app/mRNA \
        -k "$MODEL" \
        -r \
        -i "$CONTAINER_INPUT_DIR" \
        -o "$CONTAINER_OUTDIR" \
        -t "$THREADS"

    echo "Finished:           $(date)"
} > "$HOST_OUTDIR/run.log" 2>&1

echo "Done. Log written to: $HOST_OUTDIR/run.log"
