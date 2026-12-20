"""Supplementary Figure 3, "Ground-truth read assignments against true barcode"."""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mm_common as mm; __import__("os").makedirs(mm.OUT, exist_ok=True)
plt = mm.style()
from matplotlib.colors import LinearSegmentedColormap
plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11})   # +3 on the house style
PRE21 = os.environ.get("CONF_PRE21NOV") == "1"
if not PRE21: plt.rcParams.update({"font.family": "Arial", "axes.labelsize": 13.5, "xtick.labelsize": 12.5, "ytick.labelsize": 12.5})
FS = (lambda old, new: old) if PRE21 else (lambda old, new: new)
CELL = float(os.environ.get("CONF_CELL", "0.95")); BUNCH = float(os.environ.get("CONF_BUNCH", "0" if CELL == 1 else "0.8"))   # cells 5% smaller (still square), so that the right matrices clear the colour bars by more; CONF_CELL=1 redraws the figure finalised that morning (to *_cells100); CONF_BUNCH=<inches> takes that much off the figure's height, bringing the rows closer with the cells unchanged (to *_bunched)
RESIZE = (not PRE21) and (CELL != 1 or BUNCH != 0)
ROT = os.environ.get("CONF_ROT45", "1") == "1"                 # default: the chosen diagonal labels
cubes = mm.load_cubes(); H = cubes["H"]
def table(model, scope):
    t = np.zeros((4, 6))
    for fc in mm.RUNS[model]: t += H[(model, fc, scope, "default")]
    return t
PAN = [("SeqTagger", "SeqTagger, baseQ ≥ 50"), ("WDX4", "WDX4, published setting"), ("WDX10", "WDX10, published setting")]   # the model order of Figures 2 and 3
assert ROT or not RESIZE
fig = plt.figure(figsize=((11.8, 13.4 - (BUNCH if RESIZE else 0)) if ROT else (12.4, 13.2))); gs = fig.add_gridspec(len(PAN), 2, left=0.085, right=0.905, top=0.96, bottom=0.06, hspace=(0.55 if ROT else 0.42), wspace=0.22); rows = []   # 5% wider at the larger fonts: room for the SCBC labels and between the columns
for r_, (model, title) in enumerate(PAN):
    row_axes = []
    cmap = LinearSegmentedColormap.from_list("c", ["white", mm.TOOL_COL["WDX4"] if model.startswith("WDX") else mm.TOOL_COL["SeqTagger"]])
    lab = mm.PANEL_LABELS["SeqTagger" if model == "SeqTagger" else "WarpDemuX"]
    for c_, scope in enumerate(("species", "IVT")):                          # species left, IVT right, as in Figure 3B to D
        ax = fig.add_subplot(gs[r_, c_]); row_axes.append(ax); t = table(model, scope); pct = 100 * t / t.sum(1, keepdims=True)
        im = ax.imshow(pct, cmap=cmap, vmin=0, vmax=100, aspect="equal"); ax.grid(False)
        if RESIZE:   # a fixed cell, CELL times the cell of the finalised layout (width-limited there), each matrix pinned to the top left of its grid box
            FW, FH = fig.get_size_inches(); CELL_IN = CELL * min(11.8 * (0.905 - 0.085) / (2 + 0.22) / 6, 13.4 * (0.96 - 0.06) / (3 + 2 * 0.55) / 4); bx = gs[r_, c_].get_position(fig)
            assert 4 * CELL_IN / FH <= bx.height + 1e-9, "the matrix is taller than its grid box"; ax.set_position([bx.x0, bx.y1 - 4 * CELL_IN / FH, 6 * CELL_IN / FW, 4 * CELL_IN / FH])
        for i in range(4):
            for j in range(6):
                ax.text(j, i, ("–" if (model == "WDX4" and j == 4) else (f"{pct[i, j]:.1f}" if pct[i, j] >= 1 else f"{pct[i, j]:.2f}")), ha="center", va="center", fontsize=FS(11, 12.5), color="white" if pct[i, j] >= 55 else "black")   # dash: WDX4 has no unused barcodes; exact zeros print as 0.00
                rows.append(dict(model=model, setting="published", scope=scope, expected=lab[i], assigned=(lab + ["off-panel", "not assigned"])[j], reads=int(t[i, j]), row_pct=pct[i, j]))
        if ROT: ax.set_xticks(range(6)); ax.set_xticklabels(lab + ["Off-panel", "Not assigned"], fontsize=FS(11, 12.5), rotation=45, ha="right", rotation_mode="anchor")
        else: ax.set_xticks(range(6)); ax.set_xticklabels(lab + ["Off-\npanel", "Not\nassigned"], fontsize=FS(11, 12.5))
        ax.set_yticks(range(4)); ax.set_yticklabels(lab, fontsize=FS(11, 12.5))
        ax.set_xticks(np.arange(-0.5, 6), minor=True); ax.set_yticks(np.arange(-0.5, 4), minor=True); ax.grid(which="minor", color="0.85", lw=0.6); ax.tick_params(which="both", length=0)
        ax.set_title(f"{title}: {'IVT' if scope == 'IVT' else 'species'} reads", fontsize=FS(12.5, 14), loc="left")
        if c_ == 0: ax.set_ylabel("True barcode")
        if r_ == len(PAN) - 1: ax.set_xlabel("Assigned barcode")
        for s_ in ax.spines.values(): s_.set_visible(False)
    ax.apply_aspect(); q = ax.get_position()                                  # the shrunk, square-celled box
    cax = fig.add_axes([(gs[r_, 1].get_position(fig).x1 if RESIZE else q.x1) + 0.012, q.y0, 0.012, q.height]);   # RESIZE: the colour bar stays where it was, beside the full-size matrix
    fig.colorbar(im, cax=cax).set_label("Reads of the true barcode (%)", fontsize=FS(11, 12.5))
for a in fig.axes[:-1]:
    if a.get_images(): a.apply_aspect(); p = a.get_window_extent(); print(f"{a.get_title(loc='left')[:40]:40s} cell {p.width / 6:.1f} x {p.height / 4:.1f} px")
stem = ("FigS03_confusion_matrices" if ROT else "FigS03_confusion_matrices_horizontal_alternative") + ("_pre21nov" if PRE21 else ("_cells100" if not RESIZE else ("" if (CELL, BUNCH) == (0.95, 0.8) else ("_optionA" if (CELL, BUNCH) == (0.95, 0) else f"_cell{CELL:g}_bunch{BUNCH:g}"))))
fig.savefig(os.path.join(mm.OUT, os.path.basename(stem) + ".png"), dpi=300, bbox_inches="tight"); fig.savefig(os.path.join(mm.OUT, os.path.basename(stem) + ".pdf"), bbox_inches="tight")
pd.DataFrame(rows).to_csv(os.path.join(mm.OUT, "S3_confusion_80pct_table.tsv"), sep="\t", index=False, float_format="%.4f"); print(f"wrote {stem}.png")
