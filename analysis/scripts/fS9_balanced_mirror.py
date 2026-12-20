"""Supplementary Figure 9 (provisional number). The tools' own balanced validation design mirrored on the IVT reads, beside the library.
For each barcode at the tool's published threshold (WDX4 original 99% tier, WDX10 published thresholds, SeqTagger baseQ >= 50): in-panel
precision and recall with the four IVT origins at equal weight (open symbols) and in the library as sequenced (filled symbols), against
the sample's share of the species reference reads. Data: tables/T88_balanced_mirror.tsv (a19)."""
import numpy as np, pandas as pd
import mm_common as mm
plt = mm.style()
from matplotlib.lines import Line2D
t = pd.read_csv(mm.TAB + "/T88_balanced_mirror.tsv", sep="\t")
SET = {"WDX4": "99", "WDX10": "99", "SeqTagger": "q50"}; TITLE = {"WDX4": "WDX4, original 99% tier", "WDX10": "WDX10, published thresholds", "SeqTagger": "SeqTagger, baseQ ≥ 50"}
ROWS = (("balanced_precision", "library_precision", "In-panel precision (%)"), ("balanced_recall", "library_recall", "Recall (% of the sample's reads)"))
fig, axes = plt.subplots(2, 3, figsize=(10.6, 7.0), sharex=True); fig.subplots_adjust(left=0.075, right=0.985, top=0.88, bottom=0.09, hspace=0.3, wspace=0.26)
sel = pd.concat([t[(t.model == m) & (t.setting == SET[m])] for m in mm.MODELS])
lims = []
for bal, lib, _ in ROWS:
    lo = min(sel[bal].min(), sel[lib].min()); hi = max(sel[bal].max(), sel[lib].max()); pad = 0.06 * (hi - lo); lims.append((lo - pad, hi + pad))
for c_, model in enumerate(["SeqTagger", "WDX4", "WDX10"]):
    g = sel[sel.model == model]; tool = "SeqTagger" if model == "SeqTagger" else "WarpDemuX"
    for r_, (bal, lib, ylab) in enumerate(ROWS):
        ax = axes[r_, c_]
        for _, x in g.iterrows():
            ri = mm.RUNS[model].index(x.fc); col = mm.BC_COL[int(x.panel_index)]
            ax.plot([x.sample_share_pct] * 2, [x[bal], x[lib]], color=col, lw=1.0, zorder=2)
            ax.scatter(x.sample_share_pct, x[bal], marker=mm.RUN_MARK[ri], s=48, facecolor="white", edgecolor=col, linewidth=1.4, zorder=3)
            ax.scatter(x.sample_share_pct, x[lib], marker=mm.RUN_MARK[ri], s=48, color=col, edgecolor="black", linewidth=0.5, zorder=4)
        if r_ == 0 and model != "SeqTagger": ax.axhline(99.0, color=mm.REF_GREY, ls=":", lw=1.2)
        ax.set_ylim(*lims[r_]); ax.set_xlim(8, 48)
        if r_ == 0: ax.set_title(TITLE[model], loc="left", fontsize=9.5)
        if c_ == 0: ax.set_ylabel(ylab); mm.panel_letter(ax, "AB"[r_], dx=-0.2)
        if r_ == 1: ax.set_xlabel("Share of the species ground-truth reads (%)")
h = [Line2D([], [], marker="o", ls="", mfc="white", mec="0.3", mew=1.4, markersize=7, label="balanced: IVT reads, four origins at equal weight"), Line2D([], [], marker="o", ls="", color="0.3", mec="black", markersize=7, label="library: species reads, as sequenced"),
     Line2D([], [], marker="o", ls="", color="0.55", markersize=6, label="run 1"), Line2D([], [], marker="^", ls="", color="0.55", markersize=6, label="run 2")]
h += [Line2D([], [], color=mm.BC_COL[i], lw=2.4, label=f"{mm.PANEL_LABELS['WarpDemuX'][i]} / {mm.PANEL_LABELS['SeqTagger'][i]}") for i in range(4)]
fig.legend(handles=h, loc="upper center", ncol=4, fontsize=7.5, bbox_to_anchor=(0.5, 0.985), frameon=False, handletextpad=0.5, columnspacing=1.4)
mm.save(fig, "FigS9_balanced_mirror")
