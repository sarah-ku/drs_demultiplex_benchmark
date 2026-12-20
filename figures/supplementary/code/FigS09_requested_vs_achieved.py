"""Supplementary Figure 9, "Achieved precision of each sample for given target precisions in each WarpDemuX model and run, scored on the species ground-truth reads"."""
import sys; sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import os, numpy as np, pandas as pd
import mm_common as mm; __import__("os").makedirs(mm.OUT, exist_ok=True)
plt = mm.style()
PRE21 = os.environ.get("S9_PRE21NOV") == "1"
PRE22 = os.environ.get("S9_PRE22NOV") == "1"; ROW = not (PRE21 or PRE22)
if not PRE21: plt.rcParams.update({"font.family": "Arial", "xtick.labelsize": 10, "ytick.labelsize": 10, "axes.labelsize": 10.5, "legend.fontsize": 10})
FS = (lambda old, new: old) if PRE21 else (lambda old, new: new)
from matplotlib.lines import Line2D
HERE = os.path.dirname(os.path.abspath(__file__)); YLO = 95.5; XLO = 96.9                   # x from 96.9 so the 97% points are not cut by the axis
sw = pd.read_csv(mm.TAB + "/T86_target_sweep.tsv", sep="\t")
f4 = pd.read_csv(os.path.join(mm.ROOT, "data", "supplementary", "Fig4_table_tiers.tsv"), sep="\t")
H = mm.load_cubes()["H"]
# ---- the published thresholds at each setting in range, per sample-run (as fig4_aln80.py computes them)
pub = []
for model in ("WDX4", "WDX10"):
    tiers = [(T, [int(round(mm.WDX4_CUTS[b][i] * 1000)) for b in mm.WDX_BC]) for i, T in enumerate(mm.WDX4_TIERS) if T >= 97] if model == "WDX4" else [(99.0, [int(round(mm.WDX10_CUTS[b] * 1000)) for b in mm.WDX_BC])]
    for fc in mm.RUNS[model]:
        SS = mm.suf(H[(model, fc, "species")].astype(float))
        for T, oq in tiers:
            for b in range(4):
                pub.append(dict(model=model, fc=fc, tier=T, b=b, species=mm.SPECIES_COMMON[mm.SPECIES_AT[fc][b]], precision=100 * SS[b, b, oq[b]] / SS[:, b, oq[b]].sum()))
pub = pd.DataFrame(pub)
# ---- checks against Figure 4B's table: the published points, and the lines at the tiers
m = pub.merge(f4, on=["model", "fc", "tier", "species"], how="left")
assert m.precision_shipped.notna().all() and np.allclose(m.precision, m.precision_shipped, atol=1e-3), "published points differ from Fig4_table_tiers.tsv"
for _, r in m.iterrows():
    g = sw[(sw.model == r.model) & (sw.fc == r.fc) & np.isclose(sw.target, r.tier)]
    assert len(g) == 1 and abs(g[f"precision_{r.b}"].iloc[0] - r.precision_ivt) < 1e-3, f"line at the tier differs from Figure 4B: {r.model} {r.fc} {r.tier} {r.species}"
def HANDLES(): return ([Line2D([], [], color=mm.SPECIES_COL[s], lw=1.6, label=s.capitalize()) for s in mm.SPECIES_COL]
                       + [Line2D([], [], color="0.3", lw=1.2, label="line: IVT normalised"), Line2D([], [], marker="o", ls="", mfc="white", mec="0.3", mew=1.2, ms=5.5, label="hollow: published threshold")])
if ROW:   # one row, a wider gap between the pairs
    sys.path.insert(0, HERE); import print_sizes as ps, math
    fig = plt.figure(figsize=(9.6, 4.4)); outer = fig.add_gridspec(1, 2, left=0.075, right=0.99, top=0.9, bottom=0.3, wspace=0.16); AX = []
    for k in range(2):
        inner = outer[k].subgridspec(1, 2, wspace=0.2)
        for j in range(2): AX.append(fig.add_subplot(inner[0, j], sharex=AX[0] if AX else None, sharey=AX[0] if AX else None))
else:
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 8.6), sharex=True, sharey=True); fig.subplots_adjust(left=0.08, right=0.985, top=0.95, bottom=0.08, hspace=0.2, wspace=0.08)
ticks = []
for r_, model in enumerate(("WDX4", "WDX10")):
    for c_, fc in enumerate(mm.RUNS[model]):
        ax = AX[2 * r_ + c_] if ROW else axes[r_, c_]; g = sw[(sw.model == model) & (sw.fc == fc)].sort_values("target"); t = g.target.to_numpy(); tmax = t.max()
        ax.plot([XLO, 100], [XLO, 100], ":", color="0.3", lw=0.9)                       # equality only; no band (item 5)
        for b in range(4):
            sp = mm.SPECIES_COMMON[mm.SPECIES_AT[fc][b]]; col = mm.SPECIES_COL[sp]; p = g[f"precision_{b}"].to_numpy()
            assert p.min() >= YLO, f"{model} {fc} {sp} below the axis"
            ax.plot(t, p, color=col, lw=1.2, zorder=2)
            reach = float(g[f"max_predicted_{b}"].iloc[0])
            if reach < tmax:
                ticks.append((model, fc, sp, round(reach, 3)))                                    # for the caption; not drawn
            q = pub[(pub.model == model) & (pub.fc == fc) & (pub.b == b)]
            assert q.precision.min() >= YLO
            ax.plot(q.tier, q.precision, marker="o", ms=5.5, mfc="white", mec=col, mew=1.2, ls="", zorder=4)
        ax.set_xlim(XLO, 100); ax.set_ylim(YLO, 100); ax.set_xticks([97, 98, 99, 100]); ax.set_yticks([96, 97, 98, 99, 100]); ax.grid(True, lw=0.4)
        ax.set_title(f"{model}, run {c_ + 1} ({fc})", fontsize=FS(9.5, 11.5), loc="left", **({"pad": 10} if ROW else {}))   # one row: 10 pt above the plot, so the letters clear the "100" below them
        if c_ == 0 and (r_ == 0 or not ROW): ax.set_ylabel("Achieved precision (%)")
        if ROW and c_ == 1: ax.tick_params(labelleft=False)
        if ROW: ax.set_xlabel("Target precision (%)")   # on all four plots
        if r_ == 1 and not ROW: ax.set_xlabel("Target precision (%)")
        if r_ == 0 and c_ == 0 and not ROW:
            ax.legend(handles=HANDLES(),
                      fontsize=FS(7, 10), loc="lower right", labelspacing=0.25, handlelength=1.6)
assert len(ticks) == 8, ticks
if ROW:   # sizes to the floors; the key below on one line; the letters
    sc, raised = ps.enforce(fig); fig.canvas.draw(); r = fig.canvas.get_renderer()
    ybot = min(a.xaxis.label.get_window_extent(r).y0 for a in AX if a.get_xlabel()) / fig.bbox.height; x0, x1 = AX[0].get_position().x0, AX[3].get_position().x1
    LEG = fig.legend(handles=HANDLES(), loc="upper center", bbox_to_anchor=((x0 + x1) / 2, ybot - 0.025), ncol=6, frameon=False, handlelength=1.6, columnspacing=1.5, handletextpad=0.5,
                     fontsize=AX[0].get_xticklabels()[0].get_fontsize())
    sc, raised2 = ps.enforce(fig); fig.canvas.draw(); lw = LEG.get_window_extent(r).width / fig.bbox.width
    assert lw <= x1 - x0 + 1e-9, f"the key ({lw:.3f}) is wider than the row ({x1 - x0:.3f})"
    LS = math.ceil(9.3 / sc * 2) / 2
    for k, L in enumerate("AB"):
        a = AX[2 * k]; t = a._left_title; fig.text(a.get_tightbbox(r).x0 / fig.bbox.width, t.get_transform().transform(t.get_position())[1] / fig.bbox.height, L, ha="left", va="baseline", fontsize=LS, fontweight="bold")   # on the title's baseline
    print(f"print scale {sc:.3f}; raised {raised}, then {raised2}; key {lw * 9.6:.2f} in of the row's {(x1 - x0) * 9.6:.2f}; letters {LS} pt")
print("reaches inside the sweep (caption):", ticks)
OSFX = ("_oldspecies" if mm.SPECIES_OLD else "") + ("_pre21nov" if PRE21 else "") + ("_pre22nov" if PRE22 else "")
fig.savefig(os.path.join(mm.OUT, "FigS09_requested_vs_achieved" + OSFX + ".png"), dpi=300, bbox_inches="tight"); fig.savefig(os.path.join(mm.OUT, "FigS09_requested_vs_achieved" + OSFX + ".pdf"), bbox_inches="tight"); print("wrote FigS09_requested_vs_achieved" + OSFX)
