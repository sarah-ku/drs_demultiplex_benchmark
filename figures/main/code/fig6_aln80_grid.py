"""Figure 6 (Fig6_rare_samples), "The limit for rare samples"."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mm_common as mm
plt = mm.style()
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import matplotlib.transforms as mtrans
W = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output"); os.makedirs(W, exist_ok=True); TABLE = os.environ.get("FIG6_TABLE", "equalised")     # "equalised": every share from the equal-shares library (a10 equalised mode); "original": the as-sequenced library with one sample thinned
t = pd.read_csv(mm.TAB + ("/T80_composition_shift_equalised.tsv" if TABLE == "equalised" else "/T80_composition_shift.tsv"), sep="\t")
FACT = [25.0, 10.0, 5.0, 2.0, 1.0, 0.5]; XT = [25, 10, 5, 2, 1, 0.5]; TARGET = 99.0; ZOOM = os.environ.get("FIG6_ZOOM", "wdx10"); ZLO = float(os.environ.get("FIG6_ZLO", "80"))     # zoom window of D: ZLO to 100%
ANCHOR = os.environ.get("FIG6_ANCHOR", "equal")             # first point: "equal" = the equal-shares library (factor 25, every sample at the smallest one's size); "sequenced" = the library as sequenced (factor 0; each sample at its natural share, the mean of the four shares being 25%)
if ANCHOR == "sequenced":
    t = t.copy(); t.loc[t.factor == 25.0, "factor"] = -1.0; t.loc[t.factor == 0.0, "factor"] = 25.0           # the as-sequenced rows take the 25% slot (their mean share is 25%); the equal-shares rows are set aside
REACH = os.environ.get("FIG6_REACH", "0") == "1"
LINES = os.environ.get("FIG6_LINES", "1") == "1"            # FIG6_LINES=0: means as points only, no connecting curves
DCASES = os.environ.get("FIG6_DCASES", "ivt")                # cases drawn in the two-model zoom: "ivt" (IVT-normalised series only), "all", "none"
PRE19 = os.environ.get("FIG6_PRE19NOV", "0") == "1"
W10 = "" if PRE19 else os.environ.get("FIG6_W10CASES", "opaque")
SWEEP = not PRE19 and os.environ.get("FIG6_PRESWEEP", "0") != "1"   # font sweep: text sized for print as S3, S4 and Figure 5, 300 dpi, PDF; FIG6_PRESWEEP=1 redraws the figure as it stood before the sweep (to Fig6_rare_samples_presweep.png)
if SWEEP: plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11})
import print_sizes as ps; PRE21 = os.environ.get("FIG6_PRE21NOV") == "1"; DEF21 = SWEEP and W10 == "opaque" and ZOOM == "wdx10" and LINES and ANCHOR == "equal" and ZLO == 80 and TABLE == "equalised"; NEW21 = DEF21 and not PRE21   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving); FIG6_PRE21NOV=1 redraws the finalised figure (to *_pre21nov)
NEW16 = NEW21 and os.environ.get("FIG6_PRE16DEC") != "1"   # no plot titles, the model named in the keys of B and C, no "cases" entries in B's key, the rows a little closer; FIG6_PRE16DEC=1 redraws the figure as finalised before (to *_pre16dec)
if NEW21: ps.use_arial()
F = (lambda old, new: new) if SWEEP else (lambda old, new: old)
def LET(ax, letter, dx=-0.12, dy=1.06):
    if SWEEP: ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left")
    else: mm.panel_letter(ax, letter, dx=dx, dy=dy)
def axis(ax, xlabel=True):
    ax.set_xscale("log"); ax.set_xticks(XT); ax.set_xticklabels([f"{x:g}" for x in XT]); ax.minorticks_off(); ax.invert_xaxis(); ax.set_xlim(48 if ANCHOR == "sequenced" else 32, 0.4)
    if ANCHOR == "sequenced": ax.text(25, 1.01, "as sequenced\n(cases at 13 to 41%)", transform=mtrans.blended_transform_factory(ax.transData, ax.transAxes), ha="center", va="bottom", fontsize=6.8, color="0.35", linespacing=1.1)
    if xlabel: ax.set_xlabel("Share of the sample in the library (%)")
def lines(model, target):
    r = t[(t.scope == "rare sample") & (t.target == target) & t.factor.isin(FACT) & (t.model == model)]; out = {}
    for rule in ("shipped thresholds", "abundance-corrected"):
        g = r[r.rule == rule]
        cases = g.groupby(["fc", "rare_sample", "factor"]).agg(share=("share_of_library", "mean"), prec=("achieved", "mean"), reach=("within_reach", "mean")).reset_index()
        m = cases.groupby("factor").agg(share=("share", "mean"), prec=("prec", "mean"), lo=("prec", "min"), reach=("reach", "mean")).reindex(FACT); out[rule] = (m, cases)
    return out
def rules(ax, model, target, with_cases=True, dx=1.0, cases_for=("shipped thresholds", "abundance-corrected"), thin_published=False):
    col = mm.TOOL_COL[model]; d = lines(model, target)
    for rule, hollow, ls in (("shipped thresholds", False, "-"), ("abundance-corrected", True, "--")):   # published filled and solid, as in A; IVT normalisation hollow and dashed
        m, cases = d[rule]; x = m.share * dx; is_pub = rule == "shipped thresholds"
        w10 = bool(W10) and model == "WDX10"   # WDX10's published cases opaque, so they show among the IVT-normalised cases
        if with_cases and rule in cases_for: ax.scatter(cases.share * dx, cases.prec, s=16, marker="o", facecolor=("none" if (w10 and W10 == "rings") else "white") if hollow else col, edgecolor=col, linewidth=0.9 if hollow else 0.4, alpha=(0.6 if hollow else (0.95 if w10 else 0.45)), zorder=2)
        lw = (1.0 if (thin_published and is_pub) else 1.6) if LINES else 0
        ax.plot(x, m.prec, color=col, lw=lw, marker="o", ms=7, mew=1.5, ls=(ls if LINES else ""), mfc="white" if hollow else col, mec=col, zorder=4)
    return d
def reach_row(ax, d_by_model, y0=-0.075, step=0.055):
    tr = mtrans.blended_transform_factory(ax.transData, ax.transAxes)
    for k, (model, d) in enumerate(d_by_model.items()):
        m = d["abundance-corrected"][0]; y = y0 - k * step
        for x_, rc in zip(m.share, m.reach): ax.text(x_, y, f"{100 * rc:.0f}", transform=tr, ha="center", va="top", fontsize=7, color="0.35")
        ax.text(-0.02, y, f"reach {model} (%)" if len(d_by_model) > 1 else "reach (%)", transform=ax.transAxes, ha="right", va="top", fontsize=7, color="0.35")
    ax.xaxis.labelpad = 14 + 10 * (len(d_by_model) - 1)
fig = plt.figure(figsize=(11.6, (8.8 if NEW16 else 9.2))); gs = fig.add_gridspec(2, 2, hspace=(0.3 if NEW16 else 0.4), wspace=0.28, left=0.075, right=0.985, top=0.95, bottom=0.09)
# A published settings, three models
ax = fig.add_subplot(gs[0, 0]); r = t[(t.rule == "published") & (t.scope == "rare sample") & t.factor.isin(FACT)]
for model in mm.MODELS:
    g = r[r.model == model]; m = g.groupby("factor").agg(share=("share_of_library", "mean"), prec=("achieved", "mean")).reindex(FACT)
    cases = g.groupby(["fc", "rare_sample", "factor"]).agg(share=("share_of_library", "mean"), prec=("achieved", "mean")).reset_index()
    ax.scatter(cases.share, cases.prec, s=14, color=mm.TOOL_COL[model], alpha=0.45, zorder=2); ax.plot(m.share, m.prec, color=mm.TOOL_COL[model], lw=2.0 if LINES else 0, ls="-" if LINES else "", marker="o", ms=5 if LINES else 7, zorder=4, label=model)
axis(ax); ax.set_ylim(50, 100.5); ax.set_ylabel("In-panel precision of the thinned sample's barcode (%)" if PRE19 else "Precision of the thinned sample (%)")   # A labelled as B to D (the same measure)
(None if NEW16 else ax.set_title("Rare samples at the published settings", loc="left", pad=(26 if ANCHOR == "sequenced" else None))); LET(ax, "A", dx=-0.2); ax.legend(fontsize=F(8, 11), loc="lower left")
# B WDX4, C WDX10, full range
dd = {}
for slot, model, letter in ((gs[0, 1], "WDX4", "B"), (gs[1, 0], "WDX10", "C")):
    ax = fig.add_subplot(slot); dd[model] = rules(ax, model, TARGET); zoomed = (ZOOM == "both") or (ZOOM == "wdx10" and model == "WDX10")
    axis(ax); ax.set_ylim(50, 100.5)
    (None if NEW16 else ax.set_title(f"{model} at a {TARGET:g}% target", loc="left", pad=(26 if ANCHOR == "sequenced" else None))); LET(ax, letter, dx=-0.2); ax.set_ylabel("Precision of the thinned sample (%)")
    col = mm.TOOL_COL[model]; h = [Line2D([], [], marker="o", color=col, ms=7, ls="-" if LINES else "", label=(f"{model} published thresholds (nominal 99%)" if NEW16 else "published thresholds (nominal 99%)")), Line2D([], [], marker="o", mfc="white", mec=col, mew=1.5, color=col, ls="--" if LINES else "", ms=7, label=(f"{model} IVT normalisation, {TARGET:g}% target" if NEW16 else f"IVT normalisation, {TARGET:g}% target"))]
    if letter == "B" and not NEW16: h += [Line2D([], [], marker="o", ls="", mfc="0.6", mec="0.6", markersize=4, label="cases (sample × run), published"), Line2D([], [], marker="o", ls="", mfc="white", mec="0.4", mew=0.9, markersize=4, label="cases (sample × run), IVT normalised")]
    ax.legend(handles=h, fontsize=F(7, 10), loc="lower left")
    if REACH: reach_row(ax, {model: dd[model]})
    if (ZOOM == "wdx10" and model == "WDX10") or ZOOM == "both":
        ax.add_patch(Rectangle((0.4, ZLO), 31.6, 100.3 - ZLO, fill=False, ec="0.45", lw=0.8, ls=(0, (3, 2)), zorder=5)); ax.text(29, ZLO + 0.4, "D", fontsize=F(8, 12), color="0.35", fontweight="bold", va="bottom", zorder=6)
# D zoom 90 to 100
ax = fig.add_subplot(gs[1, 1]); zm = ["WDX10"] if ZOOM == "wdx10" else ["WDX4", "WDX10"]; dz = {}
for k, model in enumerate(zm): dz[model] = rules(ax, model, TARGET, with_cases=(len(zm) == 1 or DCASES != "none"), dx=(1.0 if len(zm) == 1 else (0.93 if model == "WDX4" else 1.07)), cases_for=(("abundance-corrected",) if (len(zm) > 1 and DCASES == "ivt") else ("shipped thresholds", "abundance-corrected")), thin_published=(len(zm) > 1))
axis(ax); ax.set_ylim(ZLO, 100.3); ax.set_ylabel("Precision of the thinned sample (%)")
if SWEEP:
    from matplotlib.ticker import MultipleLocator; ax.yaxis.set_major_locator(MultipleLocator(5))   # D: ticks every 5 points (the larger text gave 2.5)
(None if NEW16 else ax.set_title(("WDX10, " if ZOOM == "wdx10" else "WDX4 and WDX10, ") + f"{ZLO:g} to 100%", loc="left", pad=(26 if ANCHOR == "sequenced" else None))); LET(ax, "D", dx=-0.2)
if len(zm) > 1: ax.legend(handles=[Line2D([], [], marker="o", color=mm.TOOL_COL[m], ms=7, ls="-" if LINES else "", label=f"{m}, published thresholds") for m in zm] + [Line2D([], [], marker="o", mfc="white", mec=mm.TOOL_COL[m], mew=1.5, color=mm.TOOL_COL[m], ls="--" if LINES else "", ms=7, label=f"{m}, IVT normalisation") for m in zm], fontsize=F(7, 10), loc="lower left", ncol=1)
if REACH: reach_row(ax, dz)
default = (ZOOM == "wdx10" and LINES and ANCHOR == "equal" and ZLO == 80 and TABLE == "equalised")
out = os.path.join(W, "Fig6_rare_samples.png" if default else f"Fig6_rare_samples_grid_{ZOOM}" + ("" if LINES else "_points") + ("_seq" if ANCHOR == "sequenced" else "_equal") + ("" if TABLE == "equalised" else "_origtable") + ".png")
if PRE19: out = os.path.join(W, "Fig6_rare_samples_pre19nov.png")
elif W10 != "opaque": out = os.path.join(W, f"Fig6_rare_samples_w10cases_{W10}.png")
elif not SWEEP and default: out = os.path.join(W, "Fig6_rare_samples_presweep.png")
if DEF21 and PRE21: out = os.path.join(W, "Fig6_rare_samples_pre21nov.png")
if NEW21 and not NEW16: out = os.path.join(W, "Fig6_rare_samples_pre16dec.png")
if NEW21:   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving)
    _sc, _raised = ps.enforce(fig); print(f"print sizes: scale x{_sc:.3f}, raised {_raised}")
fig.savefig(out, dpi=F(170, 300), bbox_inches="tight"); print("wrote", os.path.relpath(out, mm.ROOT))
if SWEEP: fig.savefig(out[:-4] + ".pdf", bbox_inches="tight"); print("wrote", os.path.relpath(out[:-4] + ".pdf", mm.ROOT))
