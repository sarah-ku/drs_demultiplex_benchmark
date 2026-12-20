"""Figure 4 (file Fig4_tradeoff). Precision-retention trade-off. Supplementary Figure 5: per-barcode curves (unweighted), WDX4 tiers on IVT reads.
Layout A: the uniform confidence sweep is the WarpDemuX curve and the IVT-calibrated run curve is a black overlay to the 20-read floor.
Layout B: the IVT-calibrated run curve is the WarpDemuX curve, in the tool's colour, bold where every barcode has at least
mm.K_FLOOR misassigned IVT reads behind its cutoff and faint beyond; the uniform sweep is not drawn. Inspection variants go to working/:
the faint part stopped where the rule stops (floor_and_end), continued to the last requested precision (saturate, the main figure), and with
the uniform sweep as thin grey lines underneath (with_uniform)."""
import os, numpy as np, pandas as pd
import mm_common as mm
plt = mm.style()
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
cubes = mm.load_cubes(); H, N = cubes["H"], cubes["N"]
cur = pd.read_csv(mm.TAB + "/T50_tool_curves.tsv", sep="\t"); pt = pd.read_csv(mm.TAB + "/T51_operating_points.tsv", sep="\t")
sw = pd.read_csv(mm.TAB + "/T86_target_sweep.tsv", sep="\t"); K_FLOOR = mm.K_FLOOR; LAYOUT = mm.LAYOUT; WORK = os.path.join(mm.ROOT, "working")     # the IVT-calibrated run curve (a17)

def default_q(model):
    if model == "WDX4": return [int(round(mm.WDX4_CUTS[b][mm.WDX4_TIERS.index(99.0)] * 1000)) for b in mm.WDX_BC]
    if model == "WDX10": return [int(round(mm.WDX10_CUTS[b] * 1000)) for b in mm.WDX_BC]
    return [500] * 4

# ---------------- per-barcode curves: cutoff of ONE barcode varies, the others stay at their published setting
rows = []
for model in mm.MODELS:
    G = mm.G_ST if model == "SeqTagger" else mm.G_WDX; sc = 10.0 if model == "SeqTagger" else 1000.0; dq = default_q(model)
    for ri, fc in enumerate(mm.RUNS[model]):
        for scope in ("species", "IVT"):
            c = mm.suf(H[(model, fc, scope)]).astype(float)[:, :4, :]; n = N[(fc, scope)].astype(float); w = 1.0 / n
            for b in range(4):
                others = sum(c[b, j, dq[j]] for j in range(4) if j != b)            # reads of origin b kept on other barcodes at default
                for q in range(G + 1):
                    tot = c[:, b, q].sum()
                    if tot < 100: continue
                    wt = (w * c[:, b, q]).sum()
                    rows.append(dict(model=model, fc=fc, run=ri + 1, scope=scope, panel_index=b, q=q, cutoff=q / sc, is_default=(q == dq[b]),
                                     retention=100 * (c[b, b, q] + others) / n[b], precision=100 * c[b, b, q] / tot,
                                     precision_equal_origin=100 * w[b] * c[b, b, q] / wt, calls=tot))
pbc = pd.DataFrame(rows); mm.write_table(pbc, "T53_per_barcode_curves")

# ---------------- WDX4 original tiers, per barcode
rows = []
for ri, fc in enumerate(mm.RUNS["WDX4"]):
    for scope in ("species", "IVT"):
        c = mm.suf(H[("WDX4", fc, scope)]).astype(float)[:, :4, :]
        for b, bc in enumerate(mm.WDX_BC):
            for k, tier in enumerate(mm.WDX4_TIERS):
                q = int(round(mm.WDX4_CUTS[bc][k] * 1000)); tot = c[:, b, q].sum()
                rows.append(dict(fc=fc, run=ri + 1, scope=scope, panel_index=b, barcode=f"bc{bc:02d}", sample=mm.SPECIES_AT[fc][b], nominal=tier, cutoff=q / 1000,
                                 observed=100 * c[b, b, q] / tot, calls=tot, deviation=100 * c[b, b, q] / tot - tier))
tiers = pd.DataFrame(rows); mm.write_table(tiers, "T54_wdx4_tiers_per_barcode")


TIERMK = {"original 99%": "s", "original 99.5%": "D", "original 99.9%": "P", "baseQ ≥ 50": "*"}
def calib(model, fc):
    """Rows of the calibrated sweep for one run, sorted by target: all rows; the evidenced rows (returned by the rule, at least K_FLOOR
    misassigned IVT reads behind every barcode); the rows the rule returned."""
    g = sw[(sw.model == model) & (sw.fc == fc)].sort_values("target")
    return g, g[g.returned & (g.min_leaked >= K_FLOOR)], g[g.returned]
def seg(ax, model, fc, x, y, lw, faint):
    """Layout B: the calibrated run curve of one run in the tool's colour, bold where evidenced and faint beyond ("end": to where the
    rule stops returning cutoffs; "saturate": to the last requested precision), with a dot at the floor."""
    g, bold, ret = calib(model, fc); col = mm.TOOL_COL[model]; ls = mm.RUN_LS[mm.RUNS[model].index(fc)]
    f = {"none": None, "end": ret, "saturate": g}[faint]
    if f is not None and len(f): ax.plot(f[x], f[y], color=col, ls=ls, lw=max(0.8, 0.65 * lw), alpha=0.33, zorder=3)
    if len(bold):
        ax.plot(bold[x], bold[y], color=col, ls=ls, lw=lw, zorder=4); e = bold.iloc[-1]
        ax.scatter(e[x], e[y], marker="o", s=20, color=col, edgecolor="black", linewidth=0.5, zorder=6)
def draw_curves(ax, xlim, ylim, bands=True, markers=("baseQ ≥ 50", "original 99%", "original 99.5%", "original 99.9%"), calibrated=True, lw=1.6, uniform_wdx=True, faint="none"):
    for model in mm.MODELS:
        for ri, fc in enumerate(mm.RUNS[model]):
            g = cur[(cur.model == model) & (cur.fc == fc) & (cur.scope == "species")].sort_values("retention")
            if model == "SeqTagger" or uniform_wdx:
                grey = (model != "SeqTagger" and LAYOUT == "B")                       # layout B variant: the uniform sweep as thin grey lines underneath
                if bands and not grey: ax.fill_between(g.retention, g.precision_lo, g.precision_hi, color=mm.TOOL_COL[model], alpha=0.15, lw=0)
                if grey: ax.plot(g.retention, g.precision, color="0.72", ls=mm.RUN_LS[ri], lw=0.9, zorder=1)
                else: ax.plot(g.retention, g.precision, color=mm.TOOL_COL[model], ls=mm.RUN_LS[ri], lw=lw)
            p = pt[(pt.model == model) & (pt.fc == fc) & (pt.scope == "species")]
            for _, x in p.iterrows():
                if x.setting in markers:
                    ax.scatter(x.retention, x.precision, marker=TIERMK[x.setting], s=95 if x.setting == "baseQ ≥ 50" else 42, color=mm.TOOL_COL[model],
                               edgecolor="black", linewidth=0.7, zorder=5)
    if calibrated:
        for model in ("WDX4", "WDX10"):                                                   # IVT-calibrated per-sample cutoffs, run level
            for ri, fc in enumerate(mm.RUNS[model]):
                if LAYOUT == "A":
                    g = sw[(sw.model == model) & (sw.fc == fc) & sw.returned & (sw.min_leaked >= K_FLOOR)].sort_values("run_retention")
                    ax.plot(g.run_retention, g.run_precision, color="black", ls=mm.RUN_LS[ri], lw=1.0, zorder=4)
                    ax.scatter(g.run_retention.iloc[0], g.run_precision.iloc[0], marker="o", s=16, color="black", zorder=6)
                else: seg(ax, model, fc, "run_retention", "run_precision", lw, faint)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_xlabel("In-panel retention (%)")
def draw_all_classes(ax, uniform_wdx=True, faint="none"):
    for model in mm.MODELS:
        for ri, fc in enumerate(mm.RUNS[model]):
            g = cur[(cur.model == model) & (cur.fc == fc) & (cur.scope == "species")].sort_values("assigned_all_classes")
            if model == "SeqTagger" or uniform_wdx:
                if model != "SeqTagger" and LAYOUT == "B": ax.plot(g.assigned_all_classes, g.precision_all_classes, color="0.72", ls=mm.RUN_LS[ri], lw=0.9, zorder=1)
                else: ax.plot(g.assigned_all_classes, g.precision_all_classes, color=mm.TOOL_COL[model], ls=mm.RUN_LS[ri], lw=1.7)
            p = pt[(pt.model == model) & (pt.fc == fc) & (pt.scope == "species") & pt.setting.isin(["original 99%", "baseQ ≥ 50"])]
            for _, x in p.iterrows():
                ax.scatter(x.assigned_all_classes, x.precision_all_classes, marker=TIERMK[x.setting], s=95 if x.setting == "baseQ ≥ 50" else 42, color=mm.TOOL_COL[model], edgecolor="black", linewidth=0.7, zorder=5)
    if LAYOUT == "B":
        for model in ("WDX4", "WDX10"):
            for fc in mm.RUNS[model]: seg(ax, model, fc, "all_assigned_pct", "all_precision", 1.7, faint)
    ax.set_xlim(60, 100); ax.set_ylim(86, 100.2); ax.set_xlabel("Reads assigned to any barcode (%)")
def draw_recall(ax, uniform_wdx=True, faint="none"):
    for model in mm.MODELS:
        for ri, fc in enumerate(mm.RUNS[model]):
            g = cur[(cur.model == model) & (cur.fc == fc) & (cur.scope == "species")].sort_values("retention")
            if model == "SeqTagger" or uniform_wdx:
                if model != "SeqTagger" and LAYOUT == "B": ax.plot(g.precision, g.recall, color="0.72", ls=mm.RUN_LS[ri], lw=0.9, zorder=1)
                else: ax.plot(g.precision, g.recall, color=mm.TOOL_COL[model], ls=mm.RUN_LS[ri], lw=1.7)
            p = pt[(pt.model == model) & (pt.fc == fc) & (pt.scope == "species")]
            for _, x in p.iterrows():
                if x.setting in ("original 99%", "baseQ ≥ 50"):
                    ax.scatter(x.precision, x.recall, marker=TIERMK[x.setting], s=95 if x.setting == "baseQ ≥ 50" else 42, color=mm.TOOL_COL[model], edgecolor="black", linewidth=0.7, zorder=5)
    if LAYOUT == "B":
        for model in ("WDX4", "WDX10"):
            for fc in mm.RUNS[model]: seg(ax, model, fc, "run_precision", "run_recall", 1.7, faint)
    ax.set_xlim(97.4, 100.0); ax.set_ylim(60, 95); ax.set_xlabel("In-panel precision (%)"); ax.set_ylabel("Correctly assigned reads\n(% of species reference reads)")
def build_fig4(uniform_wdx, faint, name=None):
    fig = plt.figure(figsize=(11.2, 10.6))
    gs = fig.add_gridspec(3, 6, height_ratios=[1.12, 0.95, 1.0], hspace=0.42, wspace=0.95, left=0.07, right=0.985, top=0.965, bottom=0.075)
    # ---- A overview
    ax = fig.add_subplot(gs[0, :2]); draw_curves(ax, (0, 100), (97.3, 100.02), bands=False, markers=("baseQ ≥ 50", "original 99%"), calibrated=(LAYOUT == "B"), lw=1.4, uniform_wdx=uniform_wdx, faint=faint)
    ax.set_ylabel("In-panel precision (%)"); ax.set_title("Loaded barcodes only", loc="left"); mm.panel_letter(ax, "A", dx=-0.22)
    ax.add_patch(Rectangle((74, 98.4), 21, 1.62, fill=False, ec="0.45", lw=0.8, ls=(0, (3, 2)))); ax.text(75.2, 98.5, "B", fontsize=8, color="0.35", fontweight="bold", va="bottom")
    h = [Line2D([], [], color=mm.TOOL_COL[m], lw=2.2, label=m) for m in mm.MODELS] + [Line2D([], [], color="0.3", lw=1.5, label="run 1"), Line2D([], [], color="0.3", lw=1.5, ls="--", label="run 2"),
         Line2D([], [], marker="*", ls="", color="0.6", markeredgecolor="black", markersize=11, label="SeqTagger, baseQ ≥ 50"), Line2D([], [], marker="s", ls="", color="0.6", markeredgecolor="black", markersize=6, label="WarpDemuX, original 99%")]
    if LAYOUT == "B":
        h += [Line2D([], [], color="0.3", lw=2.0, label=f"WarpDemuX: IVT-calibrated per barcode,\n≥ {K_FLOOR} misassigned IVT reads behind every cutoff"), Line2D([], [], color="0.3", lw=1.2, alpha=0.4, label="beyond that evidence")]
        if uniform_wdx: h += [Line2D([], [], color="0.72", lw=0.9, label="WarpDemuX: one cutoff for all barcodes")]
    ax.legend(handles=h, loc="lower left", ncol=1, fontsize=7, labelspacing=0.25)
    # ---- B high retention
    ax = fig.add_subplot(gs[0, 2:4]); draw_curves(ax, (74, 95), (98.4, 100.02), bands=False, uniform_wdx=uniform_wdx, faint=faint); ax.set_ylabel("In-panel precision (%)"); ax.set_title("High retention", loc="left"); mm.panel_letter(ax, "B", dx=-0.22)
    h = [Line2D([], [], marker="s", ls="", color="0.6", markeredgecolor="black", markersize=6, label="original 99%"), Line2D([], [], marker="D", ls="", color="0.6", markeredgecolor="black", markersize=6, label="original 99.5%"),
         Line2D([], [], marker="P", ls="", color="0.6", markeredgecolor="black", markersize=7, label="original 99.9%")]
    if LAYOUT == "A": h += [Line2D([], [], color="black", lw=1.0, marker="o", markersize=4, label="IVT-calibrated per sample,\nto the 20-read floor")]
    else: h += [Line2D([], [], marker="o", ls="", color="0.3", markeredgecolor="black", markersize=4.5, label=f"evidence floor ({K_FLOOR} misassigned\nIVT reads behind a barcode)")]
    ax.legend(handles=h, loc="lower left", ncol=1, fontsize=7, labelspacing=0.25)
    # ---- C all barcodes
    ax = fig.add_subplot(gs[0, 4:]); draw_all_classes(ax, uniform_wdx, faint); ax.set_ylabel("Precision over all barcodes (%)"); ax.set_title("All barcodes of each model", loc="left"); mm.panel_letter(ax, "C", dx=-0.22)
    # ---- D per-barcode, equal-origin weighting
    for c_, model in enumerate(["SeqTagger", "WDX4", "WDX10"]):
        ax = fig.add_subplot(gs[1, 2 * c_:2 * c_ + 2])
        for ri, fc in enumerate(mm.RUNS[model]):
            for b in range(4):
                g = pbc[(pbc.model == model) & (pbc.fc == fc) & (pbc.scope == "species") & (pbc.panel_index == b)].sort_values("retention")
                ax.plot(g.retention, g.precision_equal_origin, color=mm.BC_COL[b], ls=mm.RUN_LS[ri], lw=1.1)
                dft = g[g.is_default]
                ax.scatter(dft.retention, dft.precision_equal_origin, marker=mm.RUN_MARK[ri], s=34, color=mm.BC_COL[b], edgecolor="black", linewidth=0.6, zorder=5)
        ax.set_xlim(50, 100); ax.set_ylim(97, 100.05); ax.set_title(model, fontsize=9.5); ax.set_xlabel("In-panel retention of the sample (%)")
        if c_ == 0: ax.set_ylabel("Precision, samples\nweighted equally (%)"); mm.panel_letter(ax, "D", dx=-0.27)
        if c_ == 0:
            hh = [Line2D([], [], color=mm.BC_COL[i], lw=2.2, label=f"{mm.PANEL_LABELS['WarpDemuX'][i]} / {mm.PANEL_LABELS['SeqTagger'][i]}") for i in range(4)]
            hh += [Line2D([], [], marker="o", ls="-", color="0.3", markeredgecolor="black", markersize=5, label="run 1, published setting"), Line2D([], [], marker="^", ls="--", color="0.3", markeredgecolor="black", markersize=5, label="run 2, published setting")]
            ax.legend(handles=hh, fontsize=7, loc="lower left")
    # ---- E WDX4 nominal vs observed
    ax = fig.add_subplot(gs[2, :3]); xs = {99.0: 0, 99.5: 1, 99.9: 2}
    for ri, fc in enumerate(mm.RUNS["WDX4"]):
        for b in range(4):
            g = tiers[(tiers.fc == fc) & (tiers.scope == "species") & (tiers.panel_index == b) & tiers.nominal.isin(xs)]
            ax.plot([xs[t] for t in g.nominal], g.observed, color=mm.BC_COL[b], ls=mm.RUN_LS[ri], lw=1.4, marker=mm.RUN_MARK[ri], markersize=5.5, markeredgecolor="white", markeredgewidth=0.5)
    ax.plot([0, 1, 2], [99, 99.5, 99.9], color="black", ls="--", lw=1.6, marker="_", markersize=16, label="nominal", zorder=6)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["99", "99.5", "99.9"]); ax.set_xlabel("Nominal precision of the original WDX4 thresholds (%)"); ax.set_ylabel("Observed precision (%)")
    ax.set_xlim(-0.3, 2.3); ax.set_title("WDX4 original thresholds, per barcode", loc="left"); mm.panel_letter(ax, "E", dx=-0.14)
    hh = [Line2D([], [], color=mm.BC_COL[i], lw=2.2, label=mm.PANEL_LABELS["WarpDemuX"][i]) for i in range(4)] + [Line2D([], [], color="black", ls="--", lw=1.6, label="nominal")]
    ax.legend(handles=hh, fontsize=7.5, loc="lower right", ncol=2)
    # ---- F correct assignments against precision
    ax = fig.add_subplot(gs[2, 3:]); draw_recall(ax, uniform_wdx, faint)
    ax.set_title("Correctly assigned reads at a given precision", loc="left"); mm.panel_letter(ax, "F", dx=-0.17)
    ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2.2, label=m) for m in mm.MODELS] + [Line2D([], [], marker="*", ls="", color="0.6", markeredgecolor="black", markersize=10, label="published setting, SeqTagger"), Line2D([], [], marker="s", ls="", color="0.6", markeredgecolor="black", markersize=6, label="published setting, WarpDemuX")], fontsize=7, loc="lower left")
    if name is None: mm.save(fig, "Fig4_tradeoff")
    else:
        os.makedirs(WORK, exist_ok=True); p = os.path.join(WORK, f"Fig4_variant_{name}.png"); fig.savefig(p, dpi=200, bbox_inches="tight"); plt.close(fig); print("wrote", os.path.relpath(p, mm.ROOT))
if LAYOUT == "A": build_fig4(uniform_wdx=True, faint="none")
else:
    build_fig4(uniform_wdx=False, faint="saturate")                                      # the main figure
    for name, uw, fa in (("saturate", False, "saturate"), ("floor_and_end", False, "end"), ("with_uniform", True, "saturate")): build_fig4(uw, fa, name)
xs = {99.0: 0, 99.5: 1, 99.9: 2}


# ---------------- supplementary figure: unweighted per-barcode curves; WDX4 tiers on IVT reads
fig = plt.figure(figsize=(11.2, 7.4)); gs = fig.add_gridspec(2, 6, hspace=0.42, wspace=0.95, left=0.07, right=0.985, top=0.95, bottom=0.09)
for c_, model in enumerate(["SeqTagger", "WDX4", "WDX10"]):
    ax = fig.add_subplot(gs[0, 2 * c_:2 * c_ + 2])
    for ri, fc in enumerate(mm.RUNS[model]):
        for b in range(4):
            g = pbc[(pbc.model == model) & (pbc.fc == fc) & (pbc.scope == "species") & (pbc.panel_index == b)].sort_values("retention")
            ax.plot(g.retention, g.precision, color=mm.BC_COL[b], ls=mm.RUN_LS[ri], lw=1.3); dft = g[g.is_default]
            ax.scatter(dft.retention, dft.precision, marker=mm.RUN_MARK[ri], s=34, color=mm.BC_COL[b], edgecolor="black", linewidth=0.6, zorder=5)
    ax.set_xlim(0, 100); ax.set_ylim(96, 100.05); ax.set_title(model, fontsize=9.5); ax.set_xlabel("In-panel retention of the sample (%)")
    if c_ == 0: ax.set_ylabel("Observed precision (%)"); mm.panel_letter(ax, "A", dx=-0.27)
    if c_ == 2:
        h2 = [Line2D([], [], color=mm.BC_COL[i], lw=2.2, label=f"{mm.PANEL_LABELS['WarpDemuX'][i]} / {mm.PANEL_LABELS['SeqTagger'][i]}") for i in range(4)]
        ax.legend(handles=h2 + [Line2D([], [], color="0.3", lw=1.5, label="run 1"), Line2D([], [], color="0.3", lw=1.5, ls="--", label="run 2")], fontsize=7, loc="lower left")
ax = fig.add_subplot(gs[1, :3])
for ri, fc in enumerate(mm.RUNS["WDX4"]):
    for b in range(4):
        g = tiers[(tiers.fc == fc) & (tiers.scope == "IVT") & (tiers.panel_index == b) & tiers.nominal.isin(xs)]
        ax.plot([xs[t] for t in g.nominal], g.observed, color=mm.BC_COL[b], ls=mm.RUN_LS[ri], lw=1.4, marker=mm.RUN_MARK[ri], markersize=5.5, markeredgecolor="white", markeredgewidth=0.5)
ax.plot([0, 1, 2], [99, 99.5, 99.9], color="black", ls="--", lw=1.6, marker="_", markersize=16, zorder=6)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["99", "99.5", "99.9"]); ax.set_xlabel("Nominal precision of the original WDX4 thresholds (%)"); ax.set_ylabel("Observed precision on IVT reads (%)")
ax.set_xlim(-0.3, 2.3); ax.set_title("WDX4 original thresholds on IVT reads", loc="left"); mm.panel_letter(ax, "B", dx=-0.14)
ax = fig.add_subplot(gs[1, 3:]); wt = pd.read_csv(mm.TAB + "/T33_wdx10_offpanel_identity.tsv", sep="\t")
yy = np.arange(len(wt)); nsp = {fc: N[(fc, "species")].sum() for fc in ("FC1", "FC4")}
ax.barh(yy - 0.2, 100 * wt.FC1 / nsp["FC1"], height=0.38, color=mm.FC_COL["FC1"], label="FC1"); ax.barh(yy + 0.2, 100 * wt.FC4 / nsp["FC4"], height=0.38, color=mm.FC_COL["FC4"], label="FC4")
ax.set_yticks(yy); ax.set_yticklabels([f"bc{int(b):02d}" for b in wt.w10_ship]); ax.invert_yaxis(); ax.set_xlabel("Species reference reads assigned to the barcode (%)"); ax.grid(axis="y", visible=False)
ax.set_title("WDX10 assignments to unused barcodes, published setting", loc="left"); ax.legend(fontsize=7.5); mm.panel_letter(ax, "C", dx=-0.14)
mm.save(fig, "FigS5_thresholds_supp")

v = {}
for _, x in tiers.iterrows():
    v[f"wdx4tier_{x.scope}_{x.fc}_bc{x.panel_index}_{x.nominal:g}"] = float(x.observed)
for scope in ("species", "IVT"):
    for t in (98.0, 99.0, 99.5, 99.9):
        g = tiers[(tiers.scope == scope) & (tiers.nominal == t)]
        v[f"wdx4tier_{scope}_{t:g}_min"] = float(g.observed.min()); v[f"wdx4tier_{scope}_{t:g}_max"] = float(g.observed.max()); v[f"wdx4tier_{scope}_{t:g}_n_below"] = int((g.observed < t).sum())
        v[f"wdx4tier_{scope}_{t:g}_worst_barcode"] = f"{g.loc[g.observed.idxmin(), 'barcode']} ({mm.SPECIES_COMMON[g.loc[g.observed.idxmin(), 'sample']]}, {g.loc[g.observed.idxmin(), 'fc']})"
d = pbc[(pbc.scope == "species") & pbc.is_default]
for _, x in d.iterrows():
    v[f"perbc_default_{x.model}_{x.fc}_bc{x.panel_index}_precision_equal_origin"] = float(x.precision_equal_origin); v[f"perbc_default_{x.model}_{x.fc}_bc{x.panel_index}_precision"] = float(x.precision)
for model in mm.MODELS:
    g = d[d.model == model]; v[f"perbc_default_{model}_equal_origin_min"] = float(g.precision_equal_origin.min()); v[f"perbc_default_{model}_equal_origin_max"] = float(g.precision_equal_origin.max())
    lo = pbc[(pbc.model == model) & (pbc.scope == "species")].groupby(["fc", "panel_index"]).precision_equal_origin.min()
    v[f"perbc_{model}_lowest_equal_origin_min"] = float(lo.min()); v[f"perbc_{model}_lowest_equal_origin_max"] = float(lo.max())
mm.register("tradeoff", v, "f05_tradeoff.py")
pd.set_option("display.width", 250)
print(tiers[(tiers.scope == "species") & tiers.nominal.isin([99, 99.5, 99.9])].pivot_table(index=["fc", "barcode", "sample"], columns="nominal", values="observed").round(2).to_string())
print(d.pivot_table(index=["model", "fc"], columns="panel_index", values=["precision", "precision_equal_origin"]).round(2).to_string())
