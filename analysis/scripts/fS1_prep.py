"""Placeholder step kept for the order of run_all.sh: fS1_qc.py needs the aligned-share tables that
a11_referee_checks.py writes. On a first build they do not exist yet, so empty tables are written here and
fS1_qc.py is run again after a11."""
import os, pandas as pd, mm_common as mm
for name, cols in (("T95_precision_by_aligned_fraction", ["model", "fc", "aligned_pct", "reads", "share_of_reads", "retention", "precision"]),
                   ("T95_precision_by_aligned_threshold", ["model", "fc", "min_aligned_pct", "reads", "kept_pct", "retention", "precision"])):
    p = os.path.join(mm.TAB, name + ".tsv")
    if not os.path.exists(p): pd.DataFrame(columns=cols).to_csv(p, sep="\t", index=False)
