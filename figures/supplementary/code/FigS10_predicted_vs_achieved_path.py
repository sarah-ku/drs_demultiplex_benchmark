"""Supplementary Figure 10, "Predicted and achieved precision along the per-barcode path for each WarpDemuX model and run"."""
import sys; sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import os, numpy as np, pandas as pd
import mm_common as mm; __import__("os").makedirs(mm.OUT, exist_ok=True)
plt = mm.style()
PRE21 = os.environ.get("S10_PRE21NOV") == "1"
if not PRE21: plt.rcParams.update({"font.family": "Arial", "font.size": 12, "axes.titlesize": 14, "axes.labelsize": 13, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12})
FS = (lambda old, new: old) if PRE21 else (lambda old, new: new)
def LETTER(ax, letter, dx):
    if PRE21: return mm.panel_letter(ax, letter, dx=dx)
    ax.text(dx, 1.06, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left")
from matplotlib.lines import Line2D
HERE = os.path.dirname(os.path.abspath(__file__)); OUTD = os.environ.get("S10_OUTD", ""); SUF = "" if OUTD else "_80pct"; K_FLOOR = 10
EVLINE = os.environ.get("S10_EVLINE") == "1"
gc = pd.read_csv(mm.TAB + "/T55_greedy_curves.tsv", sep="\t"); gc = gc[gc.policy == "greedy"]
runs = [(m, fc) for m in ("WDX4", "WDX10") for fc in mm.RUNS[m]]; rows = []
fig, axes = plt.subplots(2, 4, figsize=FS((15, 6.6), (11.2, 6.4)), sharex=True, **({} if PRE21 else dict(sharey="row"))); fig.subplots_adjust(left=FS(0.06, 0.1), right=0.99, top=0.95, bottom=0.1, hspace=FS(0.12, 0.16), wspace=FS(0.25, 0.2))   # new: room between one panel's 100 and the next panel's 0
for j, (model, fc) in enumerate(runs):
    g = gc[(gc.model == model) & (gc.fc == fc)].sort_values("step"); R, P, Pp, ev = g.retention.to_numpy(), g.precision.to_numpy(), g.predicted_precision.to_numpy(), (g.min_leaked >= K_FLOOR).to_numpy()
    last = int(np.flatnonzero(ev).max()) if ev.any() else -1; col = mm.TOOL_COL[model]
    ax = axes[0, j]
    if EVLINE:
        ax.plot(R, P, color=col, lw=1.8); ax.plot(R, Pp, color="black", lw=1.4, ls="--")
        if last >= 0: ax.axvline(R[last], color="0.35", lw=0.9, ls=":", zorder=1)
    else:
        ax.plot(R, P, color=col, lw=1.0, alpha=0.3); ax.plot(R, Pp, color="black", lw=1.0, ls="--", alpha=0.3)
        if last >= 0: ax.plot(R[:last + 1], P[:last + 1], color=col, lw=1.8); ax.plot(R[:last + 1], Pp[:last + 1], color="black", lw=1.4, ls="--")
    ax.set_xlim(0, 100); ax.set_ylim(98.0, 100.05); ax.set_title(f"{model}, run {mm.RUNS[model].index(fc) + 1} ({fc})", loc="left", fontsize=FS(9.5, 14)); ax.grid(True, lw=0.4)
    if j == 0:
        ax.set_ylabel("In-panel precision (%)"); LETTER(ax, "A", dx=FS(-0.2, -0.36))
        third = (Line2D([], [], color="0.35", lw=0.9, ls=":", label="prior begins: ≥ 10 misassigned IVT\nreads behind every barcode to the right") if EVLINE else
                 Line2D([], [], color="0.5", lw=1.0, alpha=0.5, label="faint: fewer than 10 misassigned IVT reads behind a barcode"))
        KEY11 = [Line2D([], [], color=mm.TOOL_COL["WDX4"], lw=1.8, label="achieved (species ground-truth reads)"), Line2D([], [], color="black", lw=1.4, ls="--", label="predicted (IVT reads, with the prior)"),
                           third]
        if PRE21: ax.legend(handles=KEY11, fontsize=7.2, loc="lower left")   # new: below the figure (end)
    ax = axes[1, j]; d = Pp - P
    if not EVLINE: ax.axhspan(-0.25, 0.25, color="0.9", lw=0)   # no band in the evidence-line version (a tolerance chosen after the results, as removed from S9)
    ax.axhline(0, color="0.4", lw=0.8)
    if EVLINE:
        ax.plot(R, d, color=col, lw=1.6)
        if last >= 0: ax.axvline(R[last], color="0.35", lw=0.9, ls=":", zorder=1)
    else:
        ax.plot(R, d, color=col, lw=1.0, alpha=0.3)
        if last >= 0: ax.plot(R[:last + 1], d[:last + 1], color=col, lw=1.6)
    ax.set_xlim(0, 100); ax.set_ylim(-0.6, 0.6); ax.set_xlabel("In-panel retention (%)"); ax.grid(True, lw=0.4)
    if j == 0: ax.set_ylabel(FS("Predicted minus achieved (points)", "Predicted minus\nachieved (points)")); LETTER(ax, "B", dx=FS(-0.2, -0.36))
    for lo, hi in ((10, 30), (30, 60), (60, 80), (80, 95)):
        m = (R >= lo) & (R < hi); rows.append(dict(model=model, fc=fc, band=f"{lo}-{hi}", mean_diff=float(d[m].mean()) if m.any() else np.nan, max_abs_diff=float(np.abs(d[m]).max()) if m.any() else np.nan, evidenced_share=float(ev[m].mean()) if m.any() else np.nan))
    rows.append(dict(model=model, fc=fc, band="retention where the evidence ends", mean_diff=np.nan, max_abs_diff=np.nan, evidenced_share=float(R[last]) if last >= 0 else np.nan))
T = pd.DataFrame(rows)
if EVLINE:                                                                                      # the mock writes no table; its numbers must equal the existing one
    import io; buf = io.StringIO(); T.to_csv(buf, sep="\t", index=False, float_format="%.4f")
    assert buf.getvalue() == open(os.path.join(mm.ROOT, "data", "supplementary", "S10_table_predicted_vs_achieved_80pct.tsv")).read(), "table differs from S10_table_predicted_vs_achieved_80pct.tsv"
else: T.to_csv(os.path.join(OUTD or mm.OUT, f"S10_table_predicted_vs_achieved{SUF}.tsv"), sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 200); print(T.round(3).to_string(index=False))
if not PRE21:   # the key below the figure, in one row, under the bottom row's axis labels
    fig.canvas.draw(); r = fig.canvas.get_renderer(); FH = fig.get_size_inches()[1] * fig.dpi; yb = min(a.xaxis.label.get_window_extent(r).y0 for a in axes[1])
    fig.legend(handles=KEY11, loc="upper center", bbox_to_anchor=(0.5 * (axes[1, 0].get_position().x0 + axes[1, 3].get_position().x1), (yb - 0.08 * fig.dpi) / FH), ncol=3, columnspacing=2.0, handlelength=2.6)
_s22png = os.path.join(OUTD or mm.OUT, f"FigS10_predicted_vs_achieved_path{'' if EVLINE else '_without_evidence_line'}{'_pre21nov' if PRE21 else ''}.png"); fig.savefig(_s22png, dpi=300, bbox_inches="tight"); fig.savefig(_s22png[:-4] + ".pdf", bbox_inches="tight"); print("wrote " + os.path.basename(_s22png))
