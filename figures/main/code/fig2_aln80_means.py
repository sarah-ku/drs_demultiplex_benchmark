"""Figure 2 (Fig2_published_settings), "Assignments at the published settings"."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mm_common as mm
plt = mm.style()
PRESWEEP = os.environ.get("FIG2_PRESWEEP", "0") == "1"; SWEEP = not PRESWEEP and os.environ.get("FIG2_PRE19NOV", "0") != "1"
if SWEEP: plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11})
F = (lambda old, new: new) if SWEEP else (lambda old, new: old)
import print_sizes as ps; PRE21 = os.environ.get("FIG2_PRE21NOV") == "1"; NEW21 = SWEEP and not PRE21   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving); FIG2_PRE21NOV=1 redraws the finalised figure (to *_pre21nov)
NEW16 = NEW21 and os.environ.get("FIG2_PRE16DEC") != "1"   # no plot titles on C and D; FIG2_PRE16DEC=1 redraws the figure as finalised before (to *_pre16dec)
if NEW21: ps.use_arial()
G = (lambda old, new: new) if NEW21 else (lambda old, new: old)
def LET(ax, letter, dx=-0.12, dy=1.06):
    if SWEEP: return ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left")
    else: mm.panel_letter(ax, letter, dx=dx, dy=dy)
from matplotlib.lines import Line2D
OUTD = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output"); os.makedirs(OUTD, exist_ok=True)
frac = pd.read_csv(mm.TAB + "/T01_default_fractions.tsv", sep="\t"); pb = pd.read_csv(mm.TAB + "/T20_default_per_barcode.tsv", sep="\t")
fig = plt.figure(figsize=(11.6, G(7.6, 8.5)))   # A taller, so its paired value labels clear each other
outer = fig.add_gridspec(2, 1, height_ratios=[G(0.95, 1.25), 1.0], hspace=0.42, left=0.07, right=0.985, top=0.95, bottom=0.12)
top = outer[0].subgridspec(1, 2, width_ratios=[1.55, 1], wspace=0.18); bot = outer[1].subgridspec(1, 2, width_ratios=[1, 1], wspace=0.24)
# ---- A
sub = top[0, 0].subgridspec(2, 3, wspace=G(0.10, 0.17), hspace=0.18)   # room between one panel's 100 and the next one's 0
cats = ["in_panel", "off_panel", "not_assigned"]; lab = ["In-panel", "Off-panel", "Not assigned"]
for r_, scope in enumerate(("IVT", "species")):
    for c_, model in enumerate(["SeqTagger", "WDX4", "WDX10"]):
        ax = fig.add_subplot(sub[r_, c_]); y0 = np.arange(3)[::-1]
        if r_ == 0: A_TOP = globals().setdefault("A_TOP", []); A_TOP.append(ax)
        if c_ == 0: A_COL0 = globals().setdefault("A_COL0", []); A_COL0.append(ax)
        for ri, fc in enumerate(mm.RUNS[model]):
            x = frac[(frac.model == model) & (frac.fc == fc) & (frac.scope == scope)].iloc[0]; v = [x[c] for c in cats]
            ax.barh(y0 + (0.5 - ri) * G(0.36, 0.42), v, height=G(0.34, 0.40), color=mm.FC_COL[fc])
            for yy, vv in zip(y0 + (0.5 - ri) * G(0.36, 0.42), v): ax.text(vv + 1.5, yy, mm.hu(vv, 1), va="center", fontsize=F(7, 10))
        ax.set_xlim(0, 118); ax.set_yticks(y0); ax.set_yticklabels(lab if c_ == 0 else []); ax.grid(axis="y", visible=False); ax.set_xticks([0, 50, 100]); ax.tick_params(axis="y", length=0)
        if r_ == 0: ax.set_title(model, fontsize=F(9.5, 12)); ax.set_xticklabels([])
        if c_ == 0: ax.set_ylabel("IVT" if scope == "IVT" else "Species", fontsize=F(9, 12), fontweight="bold")
        if r_ == 1 and c_ == 1: ax.set_xlabel("Ground-truth reads at the published settings (%)")
        if r_ == 0 and c_ == 0: A_LET = LET(ax, "A", dx=F(-0.62, -0.78), dy=1.12)
if SWEEP:   # the FC key centred over A, above its column titles (at the larger size it ran into "WDX4" and "WDX10")
    _p0, _p2 = A_TOP[0].get_position(), A_TOP[-1].get_position()
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=mm.FC_COL[f]) for f in mm.FCS], labels=mm.FCS, ncol=4, loc="lower center", bbox_to_anchor=((_p0.x0 + _p2.x1) / 2, _p0.y1 + 0.045), handlelength=1.0, columnspacing=1.2, fontsize=11)
else: fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=mm.FC_COL[f]) for f in mm.FCS], labels=mm.FCS, ncol=4, loc="upper left", bbox_to_anchor=(0.36, 1.005), handlelength=1.0, columnspacing=1.0, fontsize=F(8, 11))
# ---- B definitions (schematic to do)
ax = fig.add_subplot(top[0, 1]); ax.set_axis_off(); ax.grid(False); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
if SWEEP:   # sweep: B level with A; its content 0.015 of the width further left and its letter 0.045 left of the old edge, to unbunch the letter from the first title
    _pb = ax.get_position(); ax.set_position([_pb.x0 - 0.015, _pb.y0, _pb.width, _pb.height])
    fig.text(_pb.x0 - 0.045, fig.transFigure.inverted().transform(A_TOP[0].transAxes.transform((0, 1.12)))[1], "B", fontsize=16, fontweight="bold", va="bottom", ha="left")
else: LET(ax, "B", dx=0.0, dy=1.0)
def frac_box(y, name, num, den):
    ax.text(0.5, y + 0.19, name, ha="center", va="center", fontsize=9.5, fontweight="bold"); ax.text(0.5, y + 0.075, num, ha="center", va="center", fontsize=8.5)
    ax.plot([0.12, 0.88], [y + 0.01, y + 0.01], color="0.2", lw=0.9); ax.text(0.5, y - 0.06, den, ha="center", va="center", fontsize=8.5)
PRE19 = os.environ.get("FIG2_PRE19NOV", "0") == "1"
def frac_box_v2(y, name, num, den):
    """As frac_box, with the numerator bottom-anchored above the bar so that it may run to two lines (the title moves up with it)."""
    nl = num.count("\n") + 1
    ax.text(0.5, y + 0.19 + 0.05 * (nl - 1), name, ha="center", va="center", fontsize=9.5, fontweight="bold")
    ax.text(0.5, y + 0.056, num, ha="center", va="bottom", fontsize=8.5, linespacing=1.25)
    ax.plot([0.12, 0.88], [y + 0.01, y + 0.01], color="0.2", lw=0.9); ax.text(0.5, y - 0.06, den, ha="center", va="center", fontsize=8.5)
if PRE19:
    frac_box(0.62, "In-panel retention of a sample (%)", "its ground-truth reads assigned to any loaded barcode", "all its ground-truth reads")
    frac_box(0.14, "In-panel precision of a barcode (%)", "reads assigned to it that come from its own sample", "all ground-truth reads assigned to it")
elif not SWEEP:
    frac_box_v2(0.60, "In-panel retention of a sample (%)", "its ground-truth reads assigned to any loaded barcode\n(correct or not)", "all its ground-truth reads")
    frac_box_v2(0.12, "In-panel precision of a barcode (%)", "ground-truth reads assigned to it\nfrom the sample carrying it", "all ground-truth reads assigned to it")
else:
    def frac_box_v3(y, name, num, den, fs_t=12, fs=11, half=0.42):
        """Sweep layout: spacing in points from the bar, so the text can be larger and run to more lines without overlapping."""
        nl = num.count("\n") + 1
        ax.plot([0.5 - half, 0.5 + half], [y, y], color="0.2", lw=1.0)
        ax.annotate(num, (0.5, y), xytext=(0, 5), textcoords="offset points", ha="center", va="bottom", fontsize=fs, linespacing=1.25)
        ax.annotate(name, (0.5, y), xytext=(0, 5 + nl * fs * 1.25 * 1.2 + 8), textcoords="offset points", ha="center", va="bottom", fontsize=fs_t, fontweight="bold")
        ax.annotate(den, (0.5, y), xytext=(0, -5), textcoords="offset points", ha="center", va="top", fontsize=fs)
    frac_box_v3(0.66, "In-panel retention of a sample (%)", "its ground-truth reads assigned\nto any loaded barcode\n(correct or not)", "all its ground-truth reads")
    frac_box_v3(0.10, "In-panel precision of a barcode (%)", "ground-truth reads assigned to it\nfrom the sample carrying it", "all ground-truth reads assigned to it")
# ---- C, D: per sample, three model slots, mean tick with the two runs as markers; Total = the run's species reads pooled (T01)
MODELS = ["SeqTagger", "WDX4", "WDX10"]; OFF = {"SeqTagger": -0.26, "WDX4": 0.0, "WDX10": 0.26}; MK = {1: "o", 2: "^"}
GROUPS = [mm.SPECIES_COMMON[s].capitalize() for s in mm.SPECIES] + ["Total"]
def values(model, metric):
    """{group: {run: value}} for one model and metric (retention or precision), species reads."""
    out = {}
    g = pb[(pb.model == model) & (pb.scope == "species")]
    for s in mm.SPECIES:
        x = g[g["sample"] == s]; out[mm.SPECIES_COMMON[s].capitalize()] = {int(r.run): float(r[metric]) for _, r in x.iterrows()}
    f = frac[(frac.model == model) & (frac.scope == "species")]
    out["Total"] = {mm.RUNS[model].index(r.fc) + 1: float(r.in_panel if metric == "retention" else r.in_panel_precision) for _, r in f.iterrows()}
    return out
for k, (metric, ylab, ylim, letter) in enumerate((("retention", "In-panel retention (%)", (70, 100.5), "C"), ("precision", "In-panel precision (%)", (97.0, 100.1), "D"))):
    ax = fig.add_subplot(bot[0, k]); CD = globals().setdefault("CD", []); CD.append(ax)
    for model in MODELS:
        col = mm.TOOL_COL[model]; v = values(model, metric)
        for gi, grp in enumerate(GROUPS):
            x = gi + OFF[model]; runs = v[grp]; m = np.mean(list(runs.values()))
            ax.plot([x - 0.1, x + 0.1], [m, m], color=col, lw=2.2, solid_capstyle="butt", zorder=3)
            for run, val in runs.items(): ax.scatter(x, val, marker=MK[run], s=34, color=col, edgecolor="white", linewidth=0.5, zorder=4)   # runs centred on the tick: overlap means the runs agree
    for gi in range(1, len(GROUPS)): ax.axvline(gi - 0.5, color="0.85", lw=0.7, ls=(":" if gi < 4 else "-"))
    ax.set_xticks(range(len(GROUPS))); ax.set_xticklabels(GROUPS); ax.set_xlim(-0.55, len(GROUPS) - 0.45); ax.set_ylim(*ylim); ax.set_ylabel(ylab); ax.grid(axis="x", visible=False)
    (None if NEW16 else ax.set_title(ylab.replace(" (%)", ""), loc="left", fontsize=F(9.5, 13))); (None if SWEEP else LET(ax, letter, dx=-0.13, dy=1.04))
h = [Line2D([], [], marker="s", ls="", color=mm.TOOL_COL[m], markersize=7, label=m) for m in MODELS]
h += [Line2D([], [], color="0.3", lw=2.2, label="mean of the two runs"), Line2D([], [], marker="o", ls="", color="0.3", markersize=5.5, label="run 1"), Line2D([], [], marker="^", ls="", color="0.3", markersize=5.5, label="run 2")]
LEG_BOTTOM = fig.legend(handles=h, ncol=6, loc="lower center", bbox_to_anchor=(0.53, 0.0), fontsize=F(8, 11), columnspacing=1.4, handletextpad=0.4)
if NEW21:   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving)
    _sc, _raised = ps.enforce(fig, titles=[t_ for a_ in fig.axes if not a_.axison for t_ in a_.texts if t_.get_fontweight() in ("bold", 700)]); print(f"print sizes: scale x{_sc:.3f}, raised {_raised}")   # titles: B's two bold definition names count as headers
if SWEEP:   # C's y title left-aligned with A's row titles, D's y title starting at the horizontal centre of the whole figure; both panels moved whole, widths kept
    inv = fig.transFigure.inverted()
    def _left(a, rr): return inv.transform((a.get_window_extent(rr).x0, 0))[0]
    for _ in range(3):
        fig.canvas.draw(); rr = fig.canvas.get_renderer(); tb = fig.get_tightbbox(rr); W_in = fig.get_size_inches()[0]
        a_left = min(_left(a.yaxis.label, rr) for a in A_COL0); centre = (tb.x0 + tb.x1) / 2 / W_in
        for axx, target in ((CD[0], a_left), (CD[1], centre)):
            d = target - _left(axx.yaxis.label, rr); p_ = axx.get_position(); axx.set_position([p_.x0 + d, p_.y0, p_.width, p_.height])
    LEG_BOTTOM.set_bbox_to_anchor((centre, 0.0), transform=fig.transFigure)   # the bottom key centred on the figure
    fig.canvas.draw(); rr = fig.canvas.get_renderer(); gap = a_left - _left(A_LET, rr)   # A's letter sits this far left of A's titles; C and D the same
    for axx, letter in zip(CD, "CD"):
        p_ = axx.get_position(); fig.text(_left(axx.yaxis.label, rr) - gap, p_.y0 + 1.05 * p_.height, letter, fontsize=16, fontweight="bold", va="bottom", ha="left")
    print(f"aligned: A titles at {a_left:.4f}, C title at {_left(CD[0].yaxis.label, rr):.4f}; figure centre {centre:.4f}, D title at {_left(CD[1].yaxis.label, rr):.4f}")
if NEW21:   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving)
    _sc, _raised = ps.enforce(fig, titles=[t_ for a_ in fig.axes if not a_.axison for t_ in a_.texts if t_.get_fontweight() in ("bold", 700)]); print(f"print sizes: scale x{_sc:.3f}, raised {_raised}")   # titles: B's two bold definition names count as headers
STEM = "Fig2_published_settings_means" + ("_pre19nov" if PRE19 else "") + ("_presweep" if PRESWEEP else "") + ("_pre21nov" if SWEEP and PRE21 else "") + ("_pre16dec" if (NEW21 and not NEW16) else "")
fig.savefig(os.path.join(OUTD, STEM + ".png"), dpi=300, bbox_inches="tight"); fig.savefig(os.path.join(OUTD, STEM + ".pdf"), bbox_inches="tight"); print("wrote", STEM)
