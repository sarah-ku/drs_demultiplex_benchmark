#!/usr/bin/env bash
# Usage: qc_basecall_v6.sh <new_bam> [original_bam] [dorado_log]
set -uo pipefail
command -v samtools >/dev/null || { echo "ERROR: samtools not on PATH - run: module load samtools"; exit 1; }
BAM="$1"; ORIG="${2:-}"; LOG="${3:-}"
hr(){ printf '%.0s=' $(seq 1 72); echo; }
hr; echo "BASECALL QC: $(basename "$BAM")"; hr

echo "[1] Integrity + counts + length + quality (samtools stats)"
samtools stats "$BAM" >/tmp/qc_new.stats 2>/tmp/qc_new.err
if grep -qiE 'truncat|EOF' /tmp/qc_new.err; then
  echo "    x FAIL: $(cat /tmp/qc_new.err)"
else
  echo "    ok: file read end-to-end, no truncation (EOF intact)"
fi
grep '^SN' /tmp/qc_new.stats \
  | grep -iE 'raw total sequences:|total length:|average length:|average quality:|maximum length:' \
  | cut -f2,3 | sed 's/^/    /'

echo "[2] Provenance (@PG command line)"
samtools view -H "$BAM" | grep '^@PG' | grep -o 'CL:dorado.*' | head -1 | fold -s -w 96 | sed 's/^/    /'

if [ -n "$LOG" ] && [ -f "$LOG" ]; then
  echo "[3] Dorado completion summary"
  grep -E "reads basecalled|reads filtered|PolyA|Finished in" "$LOG" | sed 's/^.*] > /    /'
fi

echo "[4] Feature tag rates (full-file scan)"
samtools view "$BAM" | awk '
{ n++; mm=ml=pt=pi=0
  for(i=12;i<=NF;i++){ if($i~/^MM:Z:/)mm=1; else if($i~/^ML:B:/)ml=1;
                       else if($i~/^pi:Z:/)pi=1; else if($i~/^pt:i:/)pt=1 }
  MM+=mm; ML+=ml; PT+=pt; PI+=pi }
END{ if(n==0){print "    (no reads read)"; exit}
     printf "    reads:        %d\n", n
     printf "    m6A MM / ML:  %.1f%% / %.1f%%\n", 100*MM/n, 100*ML/n
     printf "    poly-A (pt):  %.1f%%\n", 100*PT/n
     printf "    split (pi):   %.2f%%\n", 100*PI/n }'

echo "[5] Poly-A tail length (called tails, >0)"
samtools view "$BAM" | grep -oE 'pt:i:[0-9]+' | sed 's/pt:i://' | awk '$1>0' | sort -n \
  | awk '{v[NR]=$1; s+=$1} END{ if(NR) printf "    n=%d  min=%d  p25=%d  median=%d  p75=%d  p95=%d  max=%d  mean=%.1f\n",
          NR, v[1], v[int(NR*.25)], v[int(NR*.5)], v[int(NR*.75)], v[int(NR*.95)], v[NR], s/NR }'

if [ -n "$ORIG" ] && [ -f "$ORIG" ]; then
  echo "[6] Comparison to original basecall"
  samtools stats "$ORIG" >/tmp/qc_orig.stats 2>/dev/null
  val(){ grep '^SN' "$1" | awk -F'\t' -v k="$2" '$2==k{print $3}'; }
  printf "    %-24s %14s %14s %8s\n" metric v6.0.0 original "delta%"
  for m in "raw total sequences:" "average length:" "average quality:" "maximum length:"; do
    a=$(val /tmp/qc_new.stats "$m"); b=$(val /tmp/qc_orig.stats "$m")
    d=$(awk -v a="$a" -v b="$b" 'BEGIN{if(b>0)printf "%+.1f",100*(a-b)/b; else print "NA"}')
    printf "    %-24s %14s %14s %8s\n" "$m" "$a" "$b" "$d"
  done
fi
hr; echo "QC complete."; hr
