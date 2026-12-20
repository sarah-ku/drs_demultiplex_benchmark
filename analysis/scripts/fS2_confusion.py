"""Supplementary Figure 2. Barcode-space confusion matrices at the published settings, plus SeqTagger with no cutoff.
Rows: expected barcode. Columns: assigned barcode, off-panel, not assigned. Runs summed; cell labels are row percentages."""
import numpy as np, pandas as pd
import mm_common as mm
plt = mm.style()
from matplotlib.colors import LinearSegmentedColormap
cubes = mm.load_cubes(); H, N = cubes["H"], cubes["N"]
def table(model, scope, setting):
    t = np.zeros((4, 6))
    for fc in mm.RUNS[model]:
        if setting == "published": t += H[(model, fc, scope, "default")]
        else:
            c = H[(model, fc, scope)].sum(-1); n = N[(fc, scope)]
            t[:, :5] += c; t[:, 5] += n - c.sum(1)
    return t
PAN = [("WDX4", "published", "WDX4, published setting"), ("WDX10", "published", "WDX10, published setting"), ("SeqTagger", "published", "SeqTagger, baseQ ≥ 50"), ("SeqTagger", "none", "SeqTagger, no cutoff")]
fig, axes = plt.subplots(4, 2, figsize=(10.2, 13.2)); fig.subplots_adjust(left=0.09, right=0.93, top=0.96, bottom=0.05, hspace=0.45, wspace=0.22); rows = []
for r_, (model, setting, title) in enumerate(PAN):
    cmap = LinearSegmentedColormap.from_list("c", ["white", mm.TOOL_COL["WDX4"] if model.startswith("WDX") else mm.TOOL_COL["SeqTagger"]])
    lab = mm.PANEL_LABELS["SeqTagger" if model == "SeqTagger" else "WarpDemuX"]
    for c_, scope in enumerate(("IVT", "species")):
        ax = axes[r_, c_]; t = table(model, scope, setting); pct = 100 * t / t.sum(1, keepdims=True)
        im = ax.imshow(pct, cmap=cmap, vmin=0, vmax=100, aspect="auto"); ax.grid(False)
        for i in range(4):
            for j in range(6):
                ax.text(j, i, ("0" if t[i, j] == 0 else (f"{pct[i, j]:.1f}" if pct[i, j] >= 1 else f"{pct[i, j]:.2f}")), ha="center", va="center", fontsize=8, color="white" if pct[i, j] >= 55 else "black")
                rows.append(dict(model=model, setting=setting, scope=scope, expected=lab[i], assigned=(lab + ["off-panel", "not assigned"])[j], reads=int(t[i, j]), row_pct=pct[i, j]))
        ax.set_xticks(range(6)); ax.set_xticklabels(lab + ["Off-\npanel", "Not\nassigned"], fontsize=8); ax.set_yticks(range(4)); ax.set_yticklabels(lab, fontsize=8)
        ax.set_xticks(np.arange(-0.5, 6), minor=True); ax.set_yticks(np.arange(-0.5, 4), minor=True); ax.grid(which="minor", color="0.85", lw=0.6); ax.tick_params(which="both", length=0)
        ax.set_title(f"{title}: {'IVT' if scope == 'IVT' else 'species'} reads", fontsize=9.5, loc="left")
        if c_ == 0: ax.set_ylabel("Expected barcode")
        if r_ == 3: ax.set_xlabel("Assigned barcode")
        for s_ in ax.spines.values(): s_.set_visible(False)
    cax = fig.add_axes([0.945, ax.get_position().y0, 0.012, ax.get_position().height]); fig.colorbar(im, cax=cax).set_label("Reads of the expected barcode (%)", fontsize=8)
mm.save(fig, "FigS3_confusion"); mm.write_table(pd.DataFrame(rows), "TS3_confusion_matrices")
