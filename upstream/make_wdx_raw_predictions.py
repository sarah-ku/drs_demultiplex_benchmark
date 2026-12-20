#!/usr/bin/env python3
"""
Materialize WarpDemuX RAW per-read predictions from the original's sharded
predictions/barcode_predictions_*.csv.gz files.

WHY THE PROBABILITIES, NOT predicted_barcode:
  The shard's `predicted_barcode` is the POST-threshold call -- reads whose top-2 margin fell below
  the per-class threshold are already overwritten to -1 (verified: the min confidence within each
  barcode == that barcode's shipped threshold, and ~2/3 of the -1 reads actually have a BARCODE as
  their max probability). So predicted_barcode carries the same information loss as the master.
  The full probability vector (p03..p12, p-1) is intact for every read, so we derive from it the
  barcode-only argmax + margin, which recovers the below-cutoff tail (both "lower the threshold" and
  "force a barcode call" analyses).

Only read_id + confidence_score + the p-columns are used, so WDX4 (p03,p04,p05,p07) vs WDX10
(p03..p12) differences are handled by parsing the header. Flowcell + model are parsed from the run
dir path (.../flowcell<N>_warpdemux_<WDXk>/...).

Usage:
  make_wdx_raw_predictions.py OUT.tsv.gz  [FCn:]RUN_DIR [[FCn:]RUN_DIR ...]
    Optional FCn: prefix sets the flowcell explicitly (overrides path parsing) -- needed for run dirs
    whose name doesn't encode the master flowcell, e.g. FC4:.../day2_flowcell2_warpdemux/...

Output (long; one row per read x model):
  read_id  flowcell  model  shipped_call  confidence_score  bc_argmax  bc_p1  bc_margin  p_reject
    shipped_call     : original post-threshold call (WDX_bcNN or WDX_reject)   [for reproducing shipped]
    confidence_score : original margin = top1-top2 over ALL classes incl p-1   [what the original thresholds]
    bc_argmax        : best barcode ignoring p-1 (always WDX_bcNN)           [the forced-choice call]
    bc_p1            : probability of that best barcode
    bc_margin        : bc_p1 - (2nd best barcode prob)  [barcode-only margin] [sweep for forced-choice]
    p_reject         : p-1, the reject-class probability
Join to the master on read_id for truth (expected_barcode) + scope (MAPQ, target_type).
"""
import sys
import os
import gzip
import glob
import re

BC_RE = re.compile(r'^p(\d+)$')          # barcode prob column, e.g. p03 -> WDX_bc03  (p-1 excluded)


def parse_model(path):
    md = re.search(r'(WDX\d+)', os.path.abspath(path), re.I)
    if not md:
        raise SystemExit(f"ERROR: cannot parse model (WDXk) from path: {path}")
    return md.group(1).upper()


def parse_flowcell(path):
    fc = re.search(r'flowcell(\d+)', os.path.abspath(path), re.I)
    if not fc:
        raise SystemExit(f"ERROR: cannot parse flowcell from path: {path}")
    return f"FC{int(fc.group(1))}"


def split_spec(spec):
    """'FC4:/path/to/run' -> ('FC4', '/path/to/run');  '/path' -> (None, '/path').
    Explicit FCn prefix overrides the path-derived flowcell -- needed because the FC4 run dirs are
    named 'day2_flowcell2_...' and would otherwise mis-parse to FC2."""
    if ":" in spec:
        head, tail = spec.split(":", 1)
        if re.fullmatch(r'FC\d+', head, re.I):
            return head.upper(), tail
    return None, spec


def bc_token(v):
    v = v.strip()
    try:
        n = int(float(v))
    except ValueError:
        return v
    return f"WDX_bc{n:02d}" if n >= 0 else "WDX_reject"


def find_shards(run_dir):
    return sorted(glob.glob(os.path.join(run_dir, "**", "barcode_predictions_*.csv.gz"), recursive=True))


def process_shard(path, fc, model, fo):
    n = 0
    with gzip.open(path, "rt") as fi:
        header = fi.readline().lstrip("#").rstrip("\n").split(",")
        bc_cols = []                     # (col_idx, "WDX_bcNN")
        rej_idx = None
        for i, name in enumerate(header):
            m = BC_RE.match(name)
            if m:
                bc_cols.append((i, f"WDX_bc{int(m.group(1)):02d}"))
            elif name == "p-1":
                rej_idx = i
        for line in fi:
            p = line.rstrip("\n").split(",")
            if len(p) < 3:
                continue
            probs = [(float(p[i]), tok) for i, tok in bc_cols]
            probs.sort(reverse=True)
            bc_p1, bc_argmax = probs[0]
            bc_p2 = probs[1][0] if len(probs) > 1 else 0.0
            p_reject = float(p[rej_idx]) if rej_idx is not None else 0.0
            fo.write(f"{p[0]}\t{fc}\t{model}\t{bc_token(p[1])}\t{p[2]}\t{bc_argmax}"
                     f"\t{bc_p1:.4f}\t{bc_p1 - bc_p2:.4f}\t{p_reject:.4f}\n")
            n += 1
    return n


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out, specs = sys.argv[1], sys.argv[2:]
    total = 0
    with gzip.open(out, "wt", newline="") as fo:
        fo.write("read_id\tflowcell\tmodel\tshipped_call\tconfidence_score\tbc_argmax\tbc_p1\tbc_margin\tp_reject\n")
        for spec in specs:
            fc_override, d = split_spec(spec)
            model = parse_model(d)
            fc = fc_override or parse_flowcell(d)
            sh = find_shards(d)
            if not sh:
                sys.stderr.write(f"WARNING: no shards under {d}\n")
                continue
            cnt = sum(process_shard(sp, fc, model, fo) for sp in sh)
            total += cnt
            sys.stderr.write(f"  {fc} {model}: {len(sh)} shards, {cnt:,} reads   [{d}]\n")
    sys.stderr.write(f"Wrote {out}: {total:,} rows\n")


if __name__ == "__main__":
    main()
