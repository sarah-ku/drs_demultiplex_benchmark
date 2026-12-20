#!/usr/bin/env bash
set -euo pipefail
command -v samtools >/dev/null || { echo "ERROR: samtools not on PATH - module load samtools"; exit 1; }
if [[ $# -ne 2 ]]; then echo "Usage: $0 <input.sorted.bam> <output.tsv>"; exit 1; fi
INPUT_BAM="$1"; OUTPUT_TSV="$2"
[[ -f "$INPUT_BAM" ]] || { echo "Error: input BAM not found: $INPUT_BAM"; exit 1; }
TMP_FILE="$(mktemp)"; trap 'rm -f "$TMP_FILE"' EXIT

{
  # Primary mapped (exclude unmapped/secondary/supplementary = 2308)
  samtools view -F 2308 "$INPUT_BAM" \
  | awk 'BEGIN{OFS="\t"}{
      if ($3 ~ /^IVT_/) { target=$3 } else { split($3,a,"_"); target=a[1] }
      mapq=$5; class=(mapq>=20)?"high_conf":"ambiguous"
      cig=$6; qlen=0; rlen=0; num=""
      for(i=1;i<=length(cig);i++){ ch=substr(cig,i,1)
        if(ch ~ /[0-9]/){num=num ch} else { v=num+0; num=""
          if(ch=="M"||ch=="="||ch=="X"){qlen+=v; rlen+=v}
          else if(ch=="I"){qlen+=v} else if(ch=="D"||ch=="N"){rlen+=v} } }
      print $1,$3,target,mapq,class,qlen,rlen }'
  # Unmapped
  samtools view -f 4 "$INPUT_BAM" \
  | awk 'BEGIN{OFS="\t"}{ print $1,"*","unmapped",0,"unmapped",0,0 }'
} | sort -k1,1 > "$TMP_FILE"

{ echo -e "read_id\treference_name\tmapping_target\tMAPQ\tmapping_class\taligned_query_length\treference_aligned_length"
  cat "$TMP_FILE"; } > "$OUTPUT_TSV"
echo "Wrote: $OUTPUT_TSV ($(($(wc -l < "$OUTPUT_TSV")-1)) reads)"
awk 'NR>1{print $5}' "$OUTPUT_TSV" | sort | uniq -c
