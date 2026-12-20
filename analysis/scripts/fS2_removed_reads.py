"""Supplementary Figure 2. The reads that the alignment requirement removes: barcode scores unchanged, errors that go to
the other loaded barcodes rather than to unused ones."""
import numpy as np, pandas as pd
import mm_common as mm
plt = mm.style()
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
t = pd.read_csv(mm.TAB + "/T98_removed_reads.tsv", sep="\t"); h = pd.read_csv(mm.TAB + "/T98_removed_reads_score_histograms.tsv", sep="\t")
fig = plt.figure(figsize=(11.2, 7.4)); gs = fig.add_gridspec(2, 3, hspace=0.55, wspace=0.26, left=0.075, right=0.985, top=0.93, bottom=0.1)
# ---- A: barcode-score distributions of assigned reads
for k, model in enumerate(mm.MODELS):
    ax = fig.add_subplot(gs[0, k])
    for ri, fc in enumerate(mm.RUNS[model]):
        for name, ls_ in (("kept", "-"), ("removed", "--")):
            g = h[(h.model == model) & (h.fc == fc) & (h.reads == name)].sort_values("bin_lower")
            surv = g.share_pct[::-1].cumsum()[::-1]            # share of assigned reads with a score at or above the bin
            ax.plot(g.bin_lower, surv, color=mm.FC_COL[fc], ls=ls_, lw=1.4)
    ax.set_title(model); ax.set_xlabel("Barcode baseQ cutoff" if model == "SeqTagger" else "Confidence cutoff"); ax.set_ylabel("Assigned reads at or above the cutoff (%)" if k == 0 else ""); ax.set_ylim(0, 102)
    if model == "SeqTagger": ax.set_xlim(30, 85)
    else: ax.set_xlim(0, 1)
    if k == 0:
        mm.panel_letter(ax, "A", dx=-0.2)
        ax.legend(handles=[Line2D([], [], color="0.3", lw=1.4, label="kept"), Line2D([], [], color="0.3", lw=1.4, ls="--", label="removed")] + [Line2D([], [], color=mm.FC_COL[f], lw=2.5, label=f) for f in mm.FCS], fontsize=7, loc="lower left", ncol=2)
# ---- B, C: fate of assigned reads at the published settings
order = [(m, fc) for m in mm.MODELS for fc in mm.RUNS[m]]
for k, (col, ylab, letter, title) in enumerate((("other_loaded_pct", "Assigned to another loaded barcode (%)", "B", "Errors to loaded barcodes"), ("unused_pct", "Assigned to an unused barcode (%)", "C", "Errors to unused barcodes"))):
    ax = fig.add_subplot(gs[1, k]); xs = []
    for i, (m, fc) in enumerate(order):
        for j, name in enumerate(("kept", "removed")):
            val = t[(t.model == m) & (t.fc == fc) & (t.reads == name)][col].iloc[0]
            ax.bar(i + (j - 0.5) * 0.36, val, width=0.34, color=mm.FC_COL[fc], alpha=1.0 if name == "removed" else 0.45, edgecolor="none")
        xs.append(i)
    ax.set_xticks(xs); ax.set_xticklabels([f"{m}\n{fc}" for m, fc in order], fontsize=6.0); ax.set_ylabel(ylab); ax.set_title(title, loc="left"); mm.panel_letter(ax, letter, dx=-0.2)
    ax.set_yscale("log"); ax.set_ylim(0.1 if k == 0 else 0.1, 20); ax.grid(axis="x", visible=False)
    if k == 0: ax.legend(handles=[Patch(color="0.3", alpha=0.45, label="kept"), Patch(color="0.3", label="removed")], fontsize=7.5, loc="upper right")
    if k == 1: ax.text(0.5, 0.15, "no unused\nbarcodes", ha="center", fontsize=7, color="0.4")
# ---- D: share of errors that are visible (to unused barcodes), kept against removed
ax = fig.add_subplot(gs[1, 2])
for i, (m, fc) in enumerate(order):
    if m == "WDX4": continue
    for j, name in enumerate(("kept", "removed")):
        val = 100 - t[(t.model == m) & (t.fc == fc) & (t.reads == name)].errors_to_loaded_pct.iloc[0]
        ax.bar(i + (j - 0.5) * 0.36, val, width=0.34, color=mm.FC_COL[fc], alpha=1.0 if name == "removed" else 0.45, edgecolor="none")
ax.set_xticks(range(len(order))); ax.set_xticklabels([f"{m}\n{fc}" for m, fc in order], fontsize=6.0); ax.set_ylim(0, 100); ax.set_ylabel("Errors that go to an unused barcode (%)")
ax.set_title("Share of the errors that are visible", loc="left"); mm.panel_letter(ax, "D", dx=-0.2); ax.grid(axis="x", visible=False)
ax.text(1, 5, "no unused\nbarcodes", ha="center", fontsize=7, color="0.4")
mm.save(fig, "FigS2_removed_reads")
