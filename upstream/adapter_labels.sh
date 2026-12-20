#!/usr/bin/env bash
# Adapter-proximal labels from the aligned BAMs (run where the aligned BAMs are; see the usage note).
# For every primary record (one per mapped read) the script reads the CIGAR and the SA tag, places every segment of the
# read (primary + supplementary) on the read's own ruler (5' = 1 ... 3' = read length, reverse-strand records flipped),
# takes the segment that reaches furthest towards the 3' end, and applies the rule:
#     label = that segment's reference   if its MAPQ is 60 and the remainder of the read after it has <= 50 non-A bases
#     label = none                       otherwise (reason: mapq, tail, or tie)
# It writes one line per read that could differ from the MAPQ >= 60 primary-alignment label (set 2): reads with more than
# one segment, reads whose tail after the last segment has more than 20 non-A bases, and reads whose primary MAPQ is below
# 60 but whose 3'-most segment has MAPQ 60. Reads with a single segment and a clean tail are not written (their label is
# the primary's, as in set 2). A summary per BAM goes to stdout and to adapter_labels/summary.txt.
# Usage:  bash adapter_labels.sh ref/alignments_v6      (needs samtools)
set -euo pipefail
DIR="${1:-ref/alignments_v6}"; cd "$DIR"; mkdir -p adapter_labels; : > adapter_labels/summary.txt
for BAM in *.sorted.bam; do
  FC="$(echo "$BAM" | sed -E 's/.*flowcell([0-9]).*/FC\1/')"; OUT="adapter_labels/${BAM%.sorted.bam}.adapter_labels.tsv"
  echo "== $BAM ($FC) $(date +%T)" | tee -a adapter_labels/summary.txt
  samtools view -F 2308 "$BAM" | awk -v OFS='\t' -v FC="$FC" -v OUT="$OUT" '
  function clips(cig, out,    i, ch, num, v, first, lead, trail, al) {       # out[1]=leading clip, out[2]=trailing clip, out[3]=aligned query length
    lead = 0; trail = 0; al = 0; num = ""; first = 1
    for (i = 1; i <= length(cig); i++) {
      ch = substr(cig, i, 1)
      if (ch ~ /[0-9]/) { num = num ch; continue }
      v = num + 0; num = ""
      if (ch == "S" || ch == "H") { if (first) lead = v; else trail = v }
      else if (ch == "M" || ch == "=" || ch == "X" || ch == "I") al += v
      first = 0
    }
    out[1] = lead; out[2] = trail; out[3] = al
  }
  function species(r) { if (r ~ /^IVT_/) { sub(/^IVT_/, "", r); sub(/_luciferase$/, "", r); return r } ; split(r, a_, "_"); return a_[1] }
  BEGIN { print "read_id", "fc", "read_len", "n_segments", "primary_ref", "primary_label", "primary_mapq", "primary_qstart", "primary_qend", "adapter_ref", "adapter_label", "adapter_mapq", "adapter_qstart", "adapter_qend", "tail_len", "tail_nonA", "max_overlap", "label", "reason", "changed" > OUT }
  {
    rname = $3; flag = $2; mapq = $5; L = length($10); if (L == 0) next
    clips($6, c); rev = (int(flag / 16) % 2 == 1)
    if (rev) { qs = c[2] + 1; qe = L - c[1] } else { qs = c[1] + 1; qe = L - c[2] }
    n = 1; S_ref[1] = rname; S_mq[1] = mapq; S_qs[1] = qs; S_qe[1] = qe
    sa = ""; for (i = 12; i <= NF; i++) if ($i ~ /^SA:Z:/) sa = substr($i, 6)
    if (sa != "") {
      m = split(sa, parts, ";")
      for (j = 1; j <= m; j++) {
        if (parts[j] == "") continue
        split(parts[j], f, ","); clips(f[4], d)
        n++; S_ref[n] = f[1]; S_mq[n] = f[5] + 0
        if (f[3] == "-") { S_qs[n] = d[2] + 1; S_qe[n] = L - d[1] } else { S_qs[n] = d[1] + 1; S_qe[n] = L - d[2] }
      }
    }
    best = 1; tie = 0
    for (k = 2; k <= n; k++) { if (S_qe[k] > S_qe[best]) { best = k; tie = 0 } else if (S_qe[k] == S_qe[best]) tie = 1 }
    tail_len = L - S_qe[best]
    if (rev) { tail = substr($10, 1, tail_len); base = "T" } else { tail = substr($10, S_qe[best] + 1, tail_len); base = "A" }
    nonA = tail_len - gsub(base, "", tail)
    ov = 0; for (k = 1; k <= n; k++) { if (k == best) continue; o = (S_qe[k] < S_qe[best] ? S_qe[k] : S_qe[best]) - (S_qs[k] > S_qs[best] ? S_qs[k] : S_qs[best]) + 1; if (o > ov) ov = o }
    plab = species(rname); alab = species(S_ref[best])
    if (tie) { label = "none"; reason = "tie" }
    else if (S_mq[best] < 60) { label = "none"; reason = "mapq" }
    else if (nonA > 50) { label = "none"; reason = "tail" }
    else { label = alab; reason = "ok" }
    set2 = (mapq >= 60) ? plab : "none"
    changed = (label != set2) ? 1 : 0
    tot++; if (n > 1) multi++; if (changed) ch++
    if (label == "none") { if (reason == "mapq") nomq++; else if (reason == "tail") notail++; else noties++ } else if (n > 1 && label != plab) relab++
    if (mapq < 60 && label != "none") added++
    if (n > 1 || nonA > 20 || (mapq < 60 && label != "none")) print $1, FC, L, n, rname, plab, mapq, S_qs[1], S_qe[1], S_ref[best], alab, S_mq[best], S_qs[best], S_qe[best], tail_len, nonA, ov, label, reason, changed > OUT
  }
  END {
    printf "primary records %d | with >1 segment %d (%.2f%%) | label changed against set 2: %d (%.2f%%) | relabelled to another segment %d | no label: mapq %d, tail %d, tie %d | labelled although primary MAPQ < 60: %d\n", tot, multi, 100 * multi / tot, ch, 100 * ch / tot, relab, nomq, notail, noties, added
  }' | tee -a adapter_labels/summary.txt
  gzip -f "$OUT"
done
echo "done: $DIR/adapter_labels/ (one .tsv.gz per BAM and summary.txt)" | tee -a adapter_labels/summary.txt
