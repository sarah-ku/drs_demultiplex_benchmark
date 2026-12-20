#!/usr/bin/env bash
set -euo pipefail
command -v samtools >/dev/null || { echo "ERROR: samtools not on PATH - module load samtools"; exit 1; }
[[ $# -eq 2 ]] || { echo "Usage: $0 <input.bam> <output.tsv>"; exit 1; }
BAM="$1"; OUT="$2"
{
  echo -e "read_id\tparent_read_id\tlength\tmean_q\thas_MM\thas_ML\tpolyA_length\tpolyA_estimation_status"
  samtools view "$BAM" | awk -F'\t' 'BEGIN{OFS="\t"}{
    parent=""; qs=""; polya=""; hasmm=0; hasml=0; haspt=0
    for(i=12;i<=NF;i++){ t=$i
      if(t ~ /^pi:Z:/) parent=substr(t,6)
      else if(t ~ /^qs:f:/) qs=substr(t,6)
      else if(t ~ /^pt:i:/){ polya=substr(t,6)+0; haspt=1 }
      else if(t ~ /^MM:/) hasmm=1
      else if(t ~ /^ML:/) hasml=1 }
    if(haspt) status=(polya>0)?"called":"not_called"; else { status="not_estimated"; polya="" }
    print $1, parent, length($10), qs, hasmm, hasml, polya, status }'
} > "$OUT"
echo "Wrote $OUT"
