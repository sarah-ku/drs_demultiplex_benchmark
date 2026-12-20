"""Supplementary Figure 11, "Figures 4C and 5 under three ground truths"."""
import os, sys, filecmp, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..", ".."); sys.path.insert(0, HERE)
import mm_common as mm; __import__("os").makedirs(mm.OUT, exist_ok=True)
plt = mm.style()
PRE25 = os.environ.get("S11_PRE25NOV") == "1"
PRE21 = os.environ.get("S11_PRE21NOV") == "1"; NEW = not PRE21
NEW17 = NEW and not PRE25 and os.environ.get("S11_PRE17DEC") != "1"   # the titles of A and of the zoomed panels removed (header)
SHORT = NEW17 and os.environ.get("S11_TALL") != "1"   # second change: the shorter figure (header)
if NEW: plt.rcParams.update({"font.family": "Arial", "font.size": 12, "axes.titlesize": 14, "axes.labelsize": 13, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12})
FS = (lambda old, new: new) if NEW else (lambda old, new: old)
LETTERS = []
def LETTER(ax, letter, dx):
    if not NEW: return mm.panel_letter(ax, letter, dx=dx)
    t_ = ax.text(dx, 1.06, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left"); LETTERS.append((ax, t_))
def ALIGN_LETTERS(fig):   # each row's letters level with the top of the row's highest title
    fig.canvas.draw(); r = fig.canvas.get_renderer(); rows_ = {}
    for ax, t_ in LETTERS: rows_.setdefault(round(ax.get_position().y1, 3), []).append((ax, t_))
    for items in rows_.values():
        top = max(tt.get_window_extent(r).y1 for ax, _ in items for tt in (ax.title, ax._left_title, ax._right_title) if tt.get_text())
        for ax, t_ in items: t_.set_va("top"); t_.set_y(ax.transAxes.inverted().transform((0, top))[1])
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Patch
from matplotlib.ticker import MultipleLocator
# ---- panel A: Figure 4C's mean error under the three truths   (verbatim from sfig_S13_three_truths_one_panel.py in the working project: the former S13, now panel A)
TIERS = [("WDX4", 97.0), ("WDX4", 98.0), ("WDX4", 99.0), ("WDX4", 99.5), ("WDX4", 99.9), ("WDX10", 99.0)]
X = {k: i + (0.4 if k[0] == "WDX10" else 0) for i, k in enumerate(TIERS)}; XL = ["97", "98", "99", "99.5", "99.9", "WDX10\n99"]
TRUTHS_A = [("aln80", "80% aligned", "#4D4D4D", "#D4D4D4"), ("unsplit", "single segment", "#893192", "#E7C9E9"), ("seg3", "3′ segment", "#AA530A", "#F4CBAF")]   # (key, name, dark, pale)
SLOT = 0.25; W = SLOT * 0.42; OFF = {t[0]: (k - 1) * SLOT for k, t in enumerate(TRUTHS_A)}
assert filecmp.cmp(os.path.join(mm.ROOT, "data", "supplementary", "S11_tiers_aln80.tsv"), os.path.join(mm.ROOT, "data", "supplementary", "Fig4_table_tiers.tsv"), shallow=False), "80% tiers differ from Figure 4C"
rows = []
for ref, name, dark, pale in TRUTHS_A:
    td = pd.read_csv(os.path.join(mm.ROOT, "data", "supplementary", f"S11_tiers_{ref}.tsv"), sep="\t"); td = td.assign(a_s=td.dev_shipped.abs(), a_i=td.dev_ivt.abs())
    for (model, T) in TIERS:
        c = td[(td.model == model) & (td.tier == T)]; assert len(c) == 8, (ref, model, T)
        r = c.groupby("fc")[["a_s", "a_i"]].mean(); assert list(r.index) == sorted(mm.RUNS[model]), (ref, model, T)
        rows.append(dict(truth=ref, model=model, tier=T, published=c.a_s.mean(), ivt_normalisation=c.a_i.mean(),
                         runs=[(fc, r.a_s[fc], r.a_i[fc]) for fc in mm.RUNS[model]]))                   # (run, published, IVT normalised), run 1 first
S = pd.DataFrame(rows)
e99 = pd.read_csv(os.path.join(mm.ROOT, "data", "supplementary", "S11_error99_by_truth.tsv"), sep="\t"); NAME = {"aln80": "80% aligned", "unsplit": "Single segment", "seg3": "3′ segment"}
for _, s in S[S.tier == 99.0].iterrows():                                                     # the 99% run markers against S11's table
    for fc, p, q in s.runs:
        e = e99[(e99.truth == NAME[s.truth]) & (e99.model == s.model) & (e99.fc == fc)].iloc[0]; assert abs(e.published - p) < 1e-3 and abs(e.ivt_normalisation - q) < 1e-3, (s.truth, s.model, fc)
three = pd.read_csv(os.path.join(mm.ROOT, "data", "supplementary", "S11_table_mean_error_three_truths.tsv"), sep="\t"); m = S.merge(three, on=["truth", "model", "tier"], suffixes=("", "_3"))
assert len(m) == 18 and np.allclose(m.published, m.published_3, atol=1e-4) and np.allclose(m.ivt_normalisation, m.ivt_normalisation_3, atol=1e-4), "differs from the three-truth table"
YMAX = 1.45; assert max(S[["published", "ivt_normalisation"]].max().max(), max(max(p, q) for rs in S.runs for _, p, q in rs)) < YMAX
# ---- panels B-J: Figure 5's curves under each truth   (verbatim from sfig_S12_truths3rows.py)
TIERMK = {"original 99%": "s", "original 99.5%": "D", "original 99.9%": "P", "baseQ ≥ 50": "*"}
BOX_B = (20, 99.6, 75, 0.42); BOX_C = (75, 98.4, 20, 1.62)
TRUTHS = [("aln80", "H_aln80", "80% aligned ground truth (as Figure 5)"), ("unsplit", "I_unsplit", "Single-segment ground truth"), ("seg3", "G_solve", "3′-segment ground truth")]
def load(build):
    tab = mm.TAB if build == "H_aln80" else os.path.join(mm.ROOT, "data", "tables_other_truths", build)
    cur = pd.read_csv(tab + "/T50_tool_curves.tsv", sep="\t"); pt = pd.read_csv(tab + "/T51_operating_points.tsv", sep="\t"); gc = pd.read_csv(tab + "/T55_greedy_curves.tsv", sep="\t"); gc = gc[gc.policy == "greedy"]
    return cur, pt, gc
def curve(model, fc, cur, gc):                                                         # as Figure 5
    if model == "SeqTagger": g = cur[(cur.model == model) & (cur.fc == fc) & (cur.scope == "species")].sort_values("retention"); return g.retention.to_numpy(), g.precision.to_numpy()
    g = gc[(gc.model == model) & (gc.fc == fc)].sort_values("step"); return g.retention.to_numpy(), g.precision.to_numpy()
def markers_on(ax, model, fc, markers, pt):                                            # as Figure 5
    p = pt[(pt.model == model) & (pt.fc == fc) & (pt.scope == "species") & pt.setting.isin(markers)]
    for _, x in p.iterrows(): ax.scatter(x.retention, x.precision, marker=TIERMK[x.setting], s=95 if x.setting == "baseQ ≥ 50" else 44, color=mm.TOOL_COL[model], edgecolor="black", linewidth=0.7, zorder=5)
def draw(ax, xlim, ylim, cur, pt, gc, markers=(), lw=1.6):                            # as Figure 5
    for model in mm.MODELS:
        for ri, fc in enumerate(mm.RUNS[model]):
            R, P = curve(model, fc, cur, gc); m = R >= 1; ax.plot(R[m], P[m], color=mm.TOOL_COL[model], ls=mm.RUN_LS[ri], lw=lw); markers_on(ax, model, fc, markers, pt)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_xlabel("In-panel retention (%)"); ax.set_ylabel("In-panel precision (%)")
# ---- layout: A on top at full width; the S12 grid below with its own spacing
_A, _ROW, _RGAP, _TGAP = 2.0, 1.85, 1.0, 1.91; _GRID = 3 * _ROW + 2 * _RGAP; _H = _A + _TGAP + _GRID + 0.975   # the shorter figure, inches: A, a curve row, the gap between curve rows, the gap between A and the rows (were 2.61, 2.32, 1.16, 2.14); 0.975 = the margins
fig = plt.figure(figsize=((11.2, _H) if SHORT else FS((13.4, 17.4), (11.2, 15.0)))); outer = fig.add_gridspec(2, 1, height_ratios=([_A, _GRID] if SHORT else [1.0, 3.55]), hspace=(_TGAP / ((_A + _GRID) / 2) if SHORT else FS(0.16, 0.36)), left=FS(0.055, 0.075), right=0.99, top=(1 - 0.375 / _H if SHORT else 0.975), bottom=(0.6 / _H if SHORT else 0.04))
gs = outer[1].subgridspec(3, 3, width_ratios=[1.25, 1.0, 1.0], hspace=(_RGAP / _ROW if SHORT else FS(0.38, 0.5)), wspace=FS(0.3, 0.36)); L = "BCDEFGHIJ"
axA = fig.add_subplot(outer[0])
# panel A   (drawing verbatim from the working project's former-S13 script; title and letter added)
ax = axA
for (model, T), x0 in X.items():
    sub = S[(S.model == model) & (S.tier == T)].set_index("truth")
    for ref, name, dark, pale in TRUTHS_A:
        x = x0 + OFF[ref]
        ax.bar(x - W / 2, sub.loc[ref, "published"], width=W, color=pale, edgecolor=dark, linewidth=0.9, zorder=3)
        ax.bar(x + W / 2, sub.loc[ref, "ivt_normalisation"], width=W, color=dark, linewidth=0, zorder=4)
        for i, (fc, p, q) in enumerate(sub.loc[ref, "runs"]):                                  # the runs, as in Figure 4C
            assert mm.RUNS[model].index(fc) == i
            for xx, v in ((x - W / 2, p), (x + W / 2, q)): ax.plot(xx, v, marker=mm.RUN_MARK[i], ms=4.6, mfc="white", mec="0.2", mew=1.0, ls="", zorder=5)
ax.set_ylim(0, YMAX); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0, 1.25]); ax.set_ylabel("Mean absolute error\nfrom target (points)")
ax.set_xticks(list(X.values())); ax.set_xticklabels(([s_ if "\n" in s_ else "WDX4\n" + s_ for s_ in XL] if SHORT else XL), fontsize=FS(8, 12)); ax.set_xlim(-0.55, 5.9); ax.grid(axis="x", visible=False); ax.axvline(4.7, ymax=0.62, color="0.8", lw=0.8)   # stops below the key
ax.set_xlabel("Target precision (%)" if SHORT else "Target precision (%): WDX4 tiers; WDX10 setting at right")
h = [Patch(facecolor=d, label=n + (" (as Figure 4C)" if r == "aln80" else "")) for r, n, d, p in TRUTHS_A] + \
    [Patch(facecolor="#D4D4D4", edgecolor="#4D4D4D", linewidth=0.9, label="published thresholds (pale)"), Patch(facecolor="#4D4D4D", label="IVT normalised (dark)")] + \
    [Line2D([], [], marker=mm.RUN_MARK[i], ls="", mfc="white", mec="0.2", mew=1.0, ms=4.6, label=f"run {i + 1}") for i in (0, 1)]
if SHORT: h = h[3:5] + [Patch(facecolor="none", edgecolor="none", label=" ")] + h[0:3] + h[5:]   # columns bars | truths | runs (a blank cell under the two bars entries)
ax.legend(handles=h, fontsize=FS(7.5, 12), loc="upper right", ncol=3, columnspacing=1.6)              # columns: truths | bars | runs
ax.set_title("Mean error from the target", loc="left")                                        # Figure 4C's own title; the legend says the 80% bars are Figure 4C's
# panels B-J   (verbatim from sfig_S12_truths3rows.py, letters from B; the overview titles kept for the swatches)
titles = []
for r, (ref, build, title) in enumerate(TRUTHS):
    cur, pt, gc = load(build)
    ax = fig.add_subplot(gs[r, 0]); draw(ax, (0, 100), (97.3, 100.02), cur, pt, gc); (ax.yaxis.set_major_locator(MultipleLocator(0.5)) if SHORT else None); titles.append((ax, ax.set_title((title.replace(" (as Figure 5)", "") if SHORT else FS(title, title.replace(" (as Figure 5)", "\n(as Figure 5)"))), loc="left"), ref)); LETTER(ax, L[3 * r], FS(-0.13, -0.27))
    for (x0, y0, w, hh), lab in ((BOX_B, L[3 * r + 1]), (BOX_C, L[3 * r + 2])):
        ax.add_patch(Rectangle((x0, y0), w, hh, fill=False, ec="0.45", lw=0.8, ls=(0, (3, 2)))); (ax.text(x0 + 0.8, y0 - 0.03, lab, fontsize=FS(8, 12), color="0.35", fontweight="bold", va="top") if (NEW and not PRE25) else ax.text(x0 + 0.8, y0 + 0.03, lab, fontsize=FS(8, 12), color="0.35", fontweight="bold", va="bottom"))   # below the box's lower-left corner (inside, H's "I" sat on SeqTagger's run-2 line)
    if r == 0 and not NEW: ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2.2, label=m) for m in mm.MODELS] + [Line2D([], [], color="0.3", lw=1.5, label="run 1"), Line2D([], [], color="0.3", lw=1.5, ls="--", label="run 2")], loc="lower left", fontsize=7.5, labelspacing=0.3)
    ax = fig.add_subplot(gs[r, 1])
    draw(ax, (BOX_B[0], BOX_B[0] + BOX_B[2]), (BOX_B[1], BOX_B[1] + BOX_B[3]), cur, pt, gc, markers=tuple(TIERMK)); (ax.yaxis.set_major_locator(MultipleLocator(0.1)) if SHORT else None); (None if NEW17 else ax.set_title("High precision", loc="left")); LETTER(ax, L[3 * r + 1], FS(-0.17, -0.33))
    if r == 0 and not NEW: ax.legend(handles=[Line2D([], [], marker="*", ls="", color="0.6", markeredgecolor="black", markersize=11, label="SeqTagger, baseQ ≥ 50"), Line2D([], [], marker="s", ls="", color="0.6", markeredgecolor="black", markersize=6, label="published 99%"),
                                  Line2D([], [], marker="D", ls="", color="0.6", markeredgecolor="black", markersize=6, label="published 99.5%"), Line2D([], [], marker="P", ls="", color="0.6", markeredgecolor="black", markersize=7, label="published 99.9%")], loc="lower left", fontsize=6.8, ncol=2, labelspacing=0.3)
    ax = fig.add_subplot(gs[r, 2]); draw(ax, (BOX_C[0], BOX_C[0] + BOX_C[2]), (BOX_C[1], BOX_C[1] + BOX_C[3]), cur, pt, gc, markers=tuple(TIERMK)); (ax.yaxis.set_major_locator(MultipleLocator(0.5)) if SHORT else None); (None if NEW17 else ax.set_title("High retention", loc="left")); LETTER(ax, L[3 * r + 2], FS(-0.17, -0.33)); ax.xaxis.set_major_locator(MultipleLocator(5))
# panel A's letter at the same distance from the axis as B's, E's and H's (dx is a fraction of the axis width)
axB = titles[0][0]; LETTER(axA, "A", FS(-0.13, -0.27) * axB.get_position().width / axA.get_position().width)
# swatches: a square of the truth's colour before each curve row's title, the title moved right by the swatch and a gap
COL = {r: d for r, n, d, p in TRUTHS_A}
fig.canvas.draw(); rend = fig.canvas.get_renderer()
for ax, t, ref in titles:
    bb = t.get_window_extent(rend); nl = t.get_text().count("\n") + 1 if NEW else 1; side = 0.62 * bb.height / nl; gap = 0.45 * side; axw = ax.get_window_extent(rend).width   # new: one line's height
    t.set_x(t.get_position()[0] + (side + gap) / axw)
    fw, fh = fig.bbox.width, fig.bbox.height; yc = (bb.y1 - 0.53 * bb.height / nl) if NEW else (bb.y0 + 0.47 * bb.height)   # new: beside the first line
    fig.patches.append(Rectangle((bb.x0 / fw, (yc - side / 2) / fh), side / fw, side / fh, transform=fig.transFigure, facecolor=COL[ref], edgecolor="none", figure=fig))
if NEW:   # the keys of B and C between A and the curve grid, in two rows, centred on the figure's axes
    ALIGN_LETTERS(fig); (axA._left_title.set_text("") if NEW17 else None); fig.canvas.draw(); r_ = fig.canvas.get_renderer(); FH = fig.bbox.height   # A's title removed after its letter is placed, so the letter stays where it was
    ya = min(t_.get_window_extent(r_).y0 for t_ in [axA.xaxis.label] + axA.get_xticklabels()) - 0.06 * fig.dpi; pA = axA.get_position(); xc = 0.5 * (pA.x0 + pA.x1)
    k1 = fig.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2.2, label=m) for m in mm.MODELS] + [Line2D([], [], color="0.3", lw=1.5, label="run 1"), Line2D([], [], color="0.3", lw=1.5, ls="--", label="run 2")],
                    loc="upper center", bbox_to_anchor=(xc, ya / FH), ncol=5, columnspacing=1.8, handlelength=2.4)
    fig.canvas.draw(); y2 = k1.get_window_extent(r_).y0
    k2 = fig.legend(handles=[Line2D([], [], marker="*", ls="", color="0.6", markeredgecolor="black", markersize=13, label="SeqTagger, baseQ ≥ 50"), Line2D([], [], marker="s", ls="", color="0.6", markeredgecolor="black", markersize=7.5, label=("WarpDemuX published 99%" if SHORT else "published 99%")),
                             Line2D([], [], marker="D", ls="", color="0.6", markeredgecolor="black", markersize=7.5, label=("WDX4 published 99.5%" if SHORT else "published 99.5%")), Line2D([], [], marker="P", ls="", color="0.6", markeredgecolor="black", markersize=8.5, label=("WDX4 published 99.9%" if SHORT else "published 99.9%"))],
                    loc="upper center", bbox_to_anchor=(xc, y2 / FH), ncol=4, columnspacing=1.8)
    fig.canvas.draw(); kb = k2.get_window_extent(r_).y0; grid = [a for a in fig.axes if a is not axA]; y1 = max(a.get_position().y1 for a in grid)
    ttop = max(tt.get_window_extent(r_).y1 for a in grid if abs(a.get_position().y1 - y1) < 1e-6 for tt in (a.title, a._left_title, a._right_title, *a.texts) if tt.get_text())
    print(f"key: {(kb - ttop) / fig.dpi:.2f} in above the curve grid's titles"); assert kb > ttop, "the key overlaps the curve grid"
if SHORT:   # A's separator line stops below its key, and the key must clear A's bars and run points
    fig.canvas.draw(); _r = fig.canvas.get_renderer(); _leg = axA.get_legend(); _hs = getattr(_leg, "legend_handles", None) or _leg.legendHandles
    _bbs = [t_.get_window_extent(_r) for t_ in _leg.get_texts() if t_.get_text().strip()] + [h_.get_window_extent(_r) for k_, h_ in enumerate(_hs) if k_ != 2]
    _v = [l_ for l_ in axA.lines if len(l_.get_xdata()) == 2 and l_.get_xdata()[0] == 4.7][0]; _low = min(bb.y0 for bb in _bbs)
    _v.set_ydata([0, axA.transAxes.inverted().transform((0, _low))[1] - 0.05])
    _rad = (4.6 / 2 + 1.0) / 72 * fig.dpi
    for l_ in axA.lines:
        if len(l_.get_xdata()) != 1: continue
        px, py = axA.transData.transform(l_.get_xydata()[0])
        assert not any(bb.x0 - _rad <= px <= bb.x1 + _rad and bb.y0 - _rad <= py <= bb.y1 + _rad for bb in _bbs), "A's key overlaps a run point"
    for p_ in axA.patches:
        pb = p_.get_window_extent(_r); assert not any(pb.x1 >= bb.x0 and pb.x0 <= bb.x1 and pb.y1 >= bb.y0 for bb in _bbs), "A's key overlaps a bar"
OUT12 = os.path.join(mm.OUT, "FigS11_three_ground_truths" + ("_pre21nov" if PRE21 else "_pre25nov" if PRE25 else ("" if SHORT else "_tall") if NEW17 else "_pre17dec"))
fig.savefig(OUT12 + ".png", dpi=FS(250, 300), bbox_inches="tight"); fig.savefig(OUT12 + ".pdf", bbox_inches="tight")
print("checks pass (A: 80% tiers = Figure 4C's table, means = the three-truth table, 99% runs = S11's table); wrote FigS11_three_ground_truths.png")
