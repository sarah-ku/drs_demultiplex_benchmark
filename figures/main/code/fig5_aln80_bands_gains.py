"""Figure 5 (Fig5_tradeoff_gains), "Precision against retention"."""
import os, sys, warnings, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mm_common as mm, mm_calib as mc
plt = mm.style(); warnings.filterwarnings("ignore", category=RuntimeWarning)
PRE19 = os.environ.get("FIG5_PRE19NOV", "0") == "1"
import print_sizes as ps; PRE21 = os.environ.get("FIG5_PRE21NOV") == "1"; NEW21 = not PRE19 and not PRE21 and os.environ.get("FIG5_BANDS", "0") != "1" and os.environ.get("FIG5_TAG", "") == ""   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving); FIG5_PRE21NOV=1 redraws the finalised figure (to *_pre21nov)
PRE16 = os.environ.get("FIG5_PRE16DEC") == "1"; NEW16 = NEW21 and not PRE16   # no plot titles; A's letter level with B's, D's and E's lowered; FIG5_PRE16DEC=1 redraws the figure as finalised before (to *_pre16dec)
if not PRE19: plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11})
if NEW21: ps.use_arial()
F = (lambda old, new: old) if PRE19 else (lambda old, new: new)
_ord = (lambda h: h) if PRE19 else (lambda h: [x for x in h if not x.get_label().startswith("SeqTagger")] + [x for x in h if x.get_label().startswith("SeqTagger")])   # B's key: the longest entry last, clear of the 99.9% markers
def LET(ax, letter, dx=-0.12, dy=1.06):
    if PRE19: mm.panel_letter(ax, letter, dx=dx, dy=dy)
    else: ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left")
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Patch
from matplotlib.ticker import MultipleLocator
OUTD = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output"); os.makedirs(OUTD, exist_ok=True)
cur = pd.read_csv(mm.TAB + "/T50_tool_curves.tsv", sep="\t"); pt = pd.read_csv(mm.TAB + "/T51_operating_points.tsv", sep="\t"); gc = pd.read_csv(mm.TAB + "/T55_greedy_curves.tsv", sep="\t"); gc = gc[gc.policy == "greedy"]
TIERMK = {"original 99%": "s", "original 99.5%": "D", "original 99.9%": "P", "baseQ ≥ 50": "*"}
BOX_B = (20, 99.6, 75, 0.42); BOX_C = (75, 98.4, 20, 1.62)
BANDS = os.environ.get("FIG5_BANDS", "0") == "1"
def curve(model, fc):
    if model == "SeqTagger": g = cur[(cur.model == model) & (cur.fc == fc) & (cur.scope == "species")].sort_values("retention"); return g.retention.to_numpy(), g.precision.to_numpy()
    g = gc[(gc.model == model) & (gc.fc == fc)].sort_values("step"); return g.retention.to_numpy(), g.precision.to_numpy()
def markers_on(ax, model, fc, markers):
    p = pt[(pt.model == model) & (pt.fc == fc) & (pt.scope == "species") & pt.setting.isin(markers)]
    for _, x in p.iterrows(): ax.scatter(x.retention, x.precision, marker=TIERMK[x.setting], s=95 if x.setting == "baseQ ≥ 50" else 44, color=mm.TOOL_COL[model], edgecolor="black", linewidth=0.7, zorder=5)
def draw(ax, xlim, ylim, markers=(), lw=1.6):
    for model in mm.MODELS:
        for ri, fc in enumerate(mm.RUNS[model]):
            R, P = curve(model, fc); m = R >= 1; ax.plot(R[m], P[m], color=mm.TOOL_COL[model], ls=mm.RUN_LS[ri], lw=lw); markers_on(ax, model, fc, markers)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_xlabel("In-panel retention (%)"); ax.set_ylabel("In-panel precision (%)")
def draw_bands(ax, xlim, ylim, markers=()):
    grid = np.arange(xlim[0], xlim[1] + 1e-9, 0.05)
    for model in mm.MODELS:
        runs = []
        for fc in mm.RUNS[model]:
            R, P = curve(model, fc); m = R >= 1; d = pd.DataFrame(dict(R=R[m], P=P[m])).groupby("R", as_index=False).P.mean().sort_values("R")
            runs.append(np.interp(grid, d.R.to_numpy(), d.P.to_numpy(), left=np.nan, right=np.nan)); markers_on(ax, model, fc, markers)
        runs = np.array(runs); both = np.isfinite(runs).all(axis=0); one = np.isfinite(runs).sum(axis=0) == 1
        lo, hi, mean = np.nanmin(runs, axis=0), np.nanmax(runs, axis=0), np.nanmean(runs, axis=0)
        ax.fill_between(grid, lo, hi, where=both, color=mm.TOOL_COL[model], alpha=0.28, lw=0)
        ax.plot(grid, np.where(both, mean, np.nan), color=mm.TOOL_COL[model], lw=1.4); ax.plot(grid, np.where(one, mean, np.nan), color=mm.TOOL_COL[model], lw=0.9, ls=":")
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_xlabel("In-panel retention (%)"); ax.set_ylabel("In-panel precision (%)")
# ---- D: the matched comparison at the published settings
cubes = mm.load_cubes(); SETS = [("WDX4", 99.0), ("WDX4", 99.5), ("WDX4", 99.9), ("WDX10", 99.0)]; rows = []
for model in ("WDX4", "WDX10"):
    D = mc.Data(cubes, model)
    for fc in D.runs:
        g = gc[(gc.model == model) & (gc.fc == fc)].sort_values("step"); R, P = g.retention.to_numpy(), g.precision.to_numpy(); Q = g[[f"cutoff_{b}" for b in range(4)]].to_numpy()
        for (m_, T) in SETS:
            if m_ != model: continue
            oq = [int(round(mm.WDX4_CUTS[b][mm.WDX4_TIERS.index(T)] * 1000)) for b in mm.WDX_BC] if model == "WDX4" else [int(round(mm.WDX10_CUTS[b] * 1000)) for b in mm.WDX_BC]
            e0 = mc.evaluate(D, fc, oq); R0, P0 = e0["run_retention"], e0["run_precision"]
            i_r = int(np.argmin(np.abs(R - R0))); e_r = mc.evaluate(D, fc, [int(round(x * 1000)) for x in Q[i_r]])
            ok = P >= P0; i_p = int(np.flatnonzero(ok)[np.argmax(R[ok])]); e_p = mc.evaluate(D, fc, [int(round(x * 1000)) for x in Q[i_p]])
            rows.append(dict(model=model, fc=fc, run=mm.RUNS[model].index(fc) + 1, tier=T, pub_prec=P0, pub_ret=R0, path_prec_same_ret=e_r["run_precision"], path_ret_same_prec=e_p["run_retention"], prec_gain=e_r["run_precision"] - P0, ret_gain=e_p["run_retention"] - R0))
tg = pd.DataFrame(rows); tg.to_csv(os.path.join(OUTD, "Fig5_table_gains" + os.environ.get("FIG5_TAG", "") + ".tsv"), sep="\t", index=False, float_format="%.4f"); print(tg.round(3).to_string(index=False))
# ---- figure
fig = plt.figure(figsize=(11.6, 9.6)); outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 0.46], hspace=0.3, left=0.06, right=0.985, top=0.93, bottom=0.06)
top = outer[0].subgridspec(2, 2, width_ratios=[1.25, 1.0], hspace=0.42, wspace=0.28); bot = outer[1].subgridspec(1, 2, wspace=0.3)
ax = fig.add_subplot(top[:, 0]); draw(ax, (0, 100), (97.3, 100.02)); (None if NEW16 else ax.set_title("Precision against retention, two runs per model", loc="left")); LET(ax, "A", dx=F(-0.13, -0.15))
for (x0, y0, w, h), lab in ((BOX_B, "B"), (BOX_C, "C")):
    ax.add_patch(Rectangle((x0, y0), w, h, fill=False, ec="0.45", lw=0.8, ls=(0, (3, 2)))); ax.text(x0 + 0.8, y0 + 0.03, lab, fontsize=F(8, 12), color="0.35", fontweight="bold", va="bottom")
ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2.2, label=m) for m in mm.MODELS] + [Line2D([], [], color="0.3", lw=1.5, label="run 1"), Line2D([], [], color="0.3", lw=1.5, ls="--", label="run 2")], loc="lower left", fontsize=F(7.5, 11), labelspacing=0.3)
ax = fig.add_subplot(top[0, 1]); (draw_bands if BANDS else draw)(ax, (BOX_B[0], BOX_B[0] + BOX_B[2]), (BOX_B[1], BOX_B[1] + BOX_B[3]), markers=tuple(TIERMK)); (None if NEW16 else ax.set_title("High precision", loc="left")); LET(ax, "B", dx=F(-0.17, -0.2))
ax.legend(handles=_ord(([Patch(facecolor="0.6", alpha=0.35, label="range of the two runs"), Line2D([], [], color="0.4", lw=1.4, label="mean of the two runs")] if BANDS else []) + [Line2D([], [], marker="*", ls="", color="0.6", markeredgecolor="black", markersize=11, label="SeqTagger, baseQ ≥ 50"), Line2D([], [], marker="s", ls="", color="0.6", markeredgecolor="black", markersize=6, label="published 99%"),
                   Line2D([], [], marker="D", ls="", color="0.6", markeredgecolor="black", markersize=6, label="published 99.5%"), Line2D([], [], marker="P", ls="", color="0.6", markeredgecolor="black", markersize=7, label="published 99.9%")]), loc="lower left", fontsize=F(6.8, 10), ncol=F(2, 1), labelspacing=0.3)
ax = fig.add_subplot(top[1, 1]); (draw_bands if BANDS else draw)(ax, (BOX_C[0], BOX_C[0] + BOX_C[2]), (BOX_C[1], BOX_C[1] + BOX_C[3]), markers=tuple(TIERMK)); (None if NEW16 else ax.set_title("High retention", loc="left")); LET(ax, "C", dx=F(-0.17, -0.2)); ax.xaxis.set_major_locator(MultipleLocator(5))
XS = [("WDX4", 99.0, "WDX4\n99%"), ("WDX4", 99.5, "WDX4\n99.5%"), ("WDX4", 99.9, "WDX4\n99.9%"), ("WDX10", 99.0, "WDX10\n99%")]   # SeqTagger left out: its single setting is a point of its own curve, and its per-barcode path is within hundredths of that curve (S21)
TITLES = ("Gain over the published setting: precision at the same retention", "Gain over the published setting: retention at the same precision")
for k, (col, ylab, fmt) in enumerate((("prec_gain", "Precision gained (points)", "{:+.2f}"), ("ret_gain", "Retention gained (points)", "{:+.1f}"))):
    ax = fig.add_subplot(bot[0, k]); vmax = 0
    for i, (model, T, lab) in enumerate(XS):
        if T is None: ax.text(i, 0.03, "0\n(on its own curve)", ha="center", va="bottom", fontsize=6.8, color="0.4", transform=ax.get_xaxis_transform()); continue
        for run in (1, 2):
            v = float(tg[(tg.model == model) & (tg.tier == T) & (tg.run == run)][col].iloc[0]); x = i + (-0.18 if run == 1 else 0.18)
            ax.bar(x, v, width=0.32, color=mm.TOOL_COL[model], hatch=None if run == 1 else "///", edgecolor=mm.TOOL_COL[model] if run == 1 else "white", linewidth=0.6); vmax = max(vmax, v)
            ax.text(x, v, (fmt if PRE19 else fmt.replace("+", "")).format(v), ha="center", va="bottom", fontsize=F(6.5, 10))
    ax.set_xticks(range(len(XS))); ax.set_xticklabels([x[2] for x in XS], fontsize=F(7.5, 11)); ax.set_xlim(-0.6, len(XS) - 0.4); ax.set_ylim(0, vmax * 1.22); ax.set_ylabel(ylab, fontsize=F(8, 12)); ax.grid(axis="x", visible=False); ax.axhline(0, color="0.3", lw=0.8)
    (None if NEW16 else ax.set_title(TITLES[k] if PRE19 else TITLES[k].replace(": ", ":\n"), loc="left", fontsize=F(9.5, 13))); LET(ax, "DE"[k], dx=F(-0.16, -0.16), dy=(1.06 if NEW16 else F(1.06, 1.12)))
    if not PRE19 and k == 0: ax.yaxis.set_major_locator(MultipleLocator(0.05))
    if k == F(0, 1): ax.legend(handles=[Patch(facecolor="0.45", label="run 1"), Patch(facecolor="0.45", hatch="///", edgecolor="white", label="run 2")], fontsize=F(7, 11), loc="upper left")
if NEW16:   # no titles: A's letter brought down level with B's (it sat a title's height above its plot)
    fig.canvas.draw(); _r = fig.canvas.get_renderer(); _axA, _axB = fig.axes[0], fig.axes[1]
    _tA = [t_ for t_ in _axA.texts if t_.get_text() == "A"][0]; _tB = [t_ for t_ in _axB.texts if t_.get_text() == "B"][0]
    _bb = _axA.get_window_extent(_r); _tA.set_y((_tB.get_window_extent(_r).y0 - _bb.y0) / _bb.height)
TAG = os.environ.get("FIG5_TAG", "")
name = ("Fig5_tradeoff_bands_gains" if BANDS else "Fig5_tradeoff_gains") + TAG + ("_pre19nov" if PRE19 else "") + ("_pre21nov" if (PRE21 and not PRE19 and not BANDS and TAG == "") else "") + ("_pre16dec" if (NEW21 and PRE16) else "") + ".png"
if NEW21:   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving)
    _sc, _raised = ps.enforce(fig); print(f"print sizes: scale x{_sc:.3f}, raised {_raised}")
fig.savefig(os.path.join(OUTD, name), dpi=F(200, 300), bbox_inches="tight"); fig.savefig(os.path.join(OUTD, name.replace(".png", ".pdf")), bbox_inches="tight"); print("wrote", name)
