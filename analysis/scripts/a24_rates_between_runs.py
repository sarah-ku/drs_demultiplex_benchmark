"""IVT transfer rates with no cutoff (among the IVT reads of a barcode called to one of the four loaded barcodes, the share called
to another loaded barcode), compared between the two runs of each WarpDemuX model and between the two models on the same reads:
the table behind a panel of Supplementary Figure 8.
Output: tables/S8_two_panel_mock_rates.tsv."""
import os, numpy as np, pandas as pd
import mm_common as mm, mm_calib as mc
from scipy.stats import chi2_contingency
cubes = mm.load_cubes(); K = {}
for model in ("WDX4", "WDX10"):
    D = mc.Data(cubes, model)
    for fc in D.runs: K[(model, fc)] = D.I[fc].sum(2).astype(float)              # IVT in-panel calls at no cutoff: true barcode x called barcode
PAIRS = [(a, b) for a in range(4) for b in range(4) if a != b]; lab = lambda a, b: f"bc{mm.WDX_BC[a]:02d}>bc{mm.WDX_BC[b]:02d}"
rows = []
for model in ("WDX4", "WDX10"):                                                  # A: between runs, same model and barcode pair
    C1, C4 = K[(model, "FC1")], K[(model, "FC4")]
    for a, b in PAIRS:
        k1, n1, k4, n4 = C1[a, b], C1[a].sum(), C4[a, b], C4[a].sum()
        rows.append(dict(panel="A between runs", group=model, pair=lab(a, b), x_rate=100 * k1 / n1, y_rate=100 * k4 / n4, x_reads=int(k1), y_reads=int(k4), x_calls=int(n1), y_calls=int(n4),
                         p=chi2_contingency(np.array([[k1, n1 - k1], [k4, n4 - k4]]), correction=False)[1]))
for fc in ("FC1", "FC4"):                                                        # B: between models, same reads
    W4, W10 = K[("WDX4", fc)], K[("WDX10", fc)]
    for a, b in PAIRS:
        rows.append(dict(panel="B between models", group=fc, pair=lab(a, b), x_rate=100 * W4[a, b] / W4[a].sum(), y_rate=100 * W10[a, b] / W10[a].sum(), x_reads=int(W4[a, b]), y_reads=int(W10[a, b]),
                         x_calls=int(W4[a].sum()), y_calls=int(W10[a].sum()), p=np.nan))
R = pd.DataFrame(rows); out = os.path.join(mm.TAB, "S8_two_panel_mock_rates.tsv"); R.to_csv(out, sep="\t", index=False, float_format="%.6g"); print("wrote", os.path.basename(out), len(R), "rows")
