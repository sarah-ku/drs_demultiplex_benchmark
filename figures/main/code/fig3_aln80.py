"""Figure 3 (Fig3_error_types), "Where misassigned reads go"."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mm_common as mm
plt = mm.style()
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import pearsonr
OUTD = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output"); os.makedirs(OUTD, exist_ok=True); PRE19 = os.environ.get("FIG3_PRE19NOV", "0") == "1"
PRESWEEP = os.environ.get("FIG3_PRESWEEP", "0") == "1"; SWEEP = not (PRE19 or PRESWEEP)
if SWEEP: plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11})
from matplotlib.ticker import FuncFormatter; import print_sizes as ps; PRE21 = os.environ.get("FIG3_PRE21NOV") == "1"; NEW21 = SWEEP and not PRE21   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving); FIG3_PRE21NOV=1 redraws the finalised figure (to *_pre21nov)
NEW16 = NEW21 and os.environ.get("FIG3_PRE16DEC") != "1"   # no plot titles apart from the model name above B-D, E split into E and F, colour bar label without ", capped at 1"; FIG3_PRE16DEC=1 redraws the figure as finalised before (to *_pre16dec)
CENTRE = NEW16 and os.environ.get("FIG3_NAMES_LEFT") != "1"   # the model names of B-D centred over each pair of matrices; FIG3_NAMES_LEFT=1 redraws the figure as finalised before (to *_names_left)
if NEW21: ps.use_arial()
G = (lambda old, new: new) if NEW21 else (lambda old, new: old)
PH = []   # the panel headers drawn as text ("<model>, published setting"), given the title size
F = (lambda old, new: new) if SWEEP else (lambda old, new: old)
cubes = mm.load_cubes(); H, N = cubes["H"], cubes["N"]
al = pd.read_csv(mm.TAB + "/T30_allocation.tsv", sep="\t"); sw = pd.read_csv(mm.TAB + "/T31_seqtagger_baseq_sweep.tsv", sep="\t"); eq = al.groupby(["model", "scope", "setting"], sort=False).mean(numeric_only=True).reset_index()
# ---- the in-panel allocation matrices and their agreement
def inpanel(model, scope, fc=None):
    t = np.zeros((4, 6))
    for f in ([fc] if fc else mm.RUNS[model]): t += H[(model, f, scope, "default")]
    return 100 * t[:, :4] / t.sum(1, keepdims=True)
rows, agree = [], []; off = ~np.eye(4, dtype=bool)
for model in ("SeqTagger", "WDX4", "WDX10"):
    lab = mm.PANEL_LABELS[mm.TOOL_OF_FC[mm.RUNS[model][0]]]
    for scope in ("species", "IVT"):
        for fc in list(mm.RUNS[model]) + [None]:
            R = inpanel(model, scope, fc)
            for i in range(4):
                for j in range(4): rows.append(dict(model=model, scope=scope, run=(fc or "both"), true_barcode=lab[i], assigned_barcode=lab[j], share_pct=R[i, j]))
    S, I = inpanel(model, "species")[off], inpanel(model, "IVT")[off]; ok = (S > 0) & (I > 0)
    a, b = [inpanel(model, "species", fc)[off] for fc in mm.RUNS[model]]; ok2 = (a > 0) & (b > 0)
    agree.append(dict(model=model, comparison="species against IVT, runs summed", cells=int(ok.sum()), pearson_r_log10=pearsonr(np.log10(S[ok]), np.log10(I[ok]))[0], median_ratio=float(np.median(S[ok] / I[ok]))))
    agree.append(dict(model=model, comparison="species, run 1 against run 2", cells=int(ok2.sum()), pearson_r_log10=pearsonr(np.log10(a[ok2]), np.log10(b[ok2]))[0], median_ratio=float(np.median(a[ok2] / b[ok2]))))
pd.DataFrame(rows).to_csv(os.path.join(OUTD, "Fig3_table_inpanel_rates.tsv"), sep="\t", index=False, float_format="%.4f"); AG = pd.DataFrame(agree); AG.to_csv(os.path.join(OUTD, "Fig3_rate_agreement.tsv"), sep="\t", index=False, float_format="%.3f"); print(AG.round(3).to_string(index=False))
# ---- figure
fig = plt.figure(figsize=(12.0, (12.5 if NEW16 else G(F(11.6, 12.4), 13.6)))); gs = fig.add_gridspec(3, 10, height_ratios=[G(F(0.9, 1.05), 1.35), 0.9, 0.8],   # A taller, so its two-line row labels clear each other
    hspace=(0.66 if NEW16 else F(0.62, 0.78)), wspace=1.6, left=0.085, right=0.955, top=0.955, bottom=0.055); TP = F(30, 40); LET, AXES, LETKW = {}, {}, dict(fontsize=F(12, 16), fontweight="bold", va="bottom", ha="left")
# A
ax = fig.add_subplot(gs[0, 0:5]); axA = ax; cats = ["correct", "in_panel_incorrect", "off_panel", "not_assigned"]; ccol = {"correct": "0.80", "in_panel_incorrect": "#B2182B", "off_panel": "white", "not_assigned": "white"}; HATCH = {"off_panel": "////"}
names = ["Correct - SeqTagger", "Correct - WDX4", "Correct - WDX10", "Loaded barcode, incorrect", "Off-panel call", "Not assigned"]; yl, y = [], 0
for model in ["SeqTagger", "WDX4", "WDX10"]:
    for setting in ("no cutoff", "published"):
        x = eq[(eq.model == model) & (eq.scope == "species") & (eq.setting == setting)].iloc[0]; left = 0
        for c in cats: ax.barh(y, x[c], left=left, color=mm.TOOL_COL[model] if c == "correct" else ccol[c], edgecolor=("black" if c in HATCH else "0.4"), linewidth=0.4, height=0.72, alpha=0.9 if c == "correct" else 1, hatch=HATCH.get(c)); left += x[c]
        ax.text(101.5, y, mm.hu(x['in_panel_incorrect'], 2), va="center", fontsize=F(7, 10), color=ccol["in_panel_incorrect"]); yl.append(f"{model}\n{(('published threshold' if PRE19 else 'published setting')) if setting == 'published' else 'no cutoff'}"); y += 1
    y += 0.35
ax.set_yticks([0, 1, 2.35, 3.35, 4.7, 5.7]); ax.set_yticklabels(yl, fontsize=F(8, 11), linespacing=F(1.15, 1.05)); ax.invert_yaxis(); ax.set_xlim(0, 122); ax.set_xticks([0, 25, 50, 75, 100]); ax.grid(axis="y", visible=False); ax.set_xlabel("Species ground-truth reads (%)"); ax.text(101.5, F(-0.8, -0.66), "incorrect (%)", fontsize=F(7, 10), color=ccol["in_panel_incorrect"]); ax.spines["bottom"].set_bounds(0, 100)
h = [plt.Rectangle((0, 0), 1, 1, fc=mm.TOOL_COL[m], ec="0.4", lw=0.4, alpha=0.9) for m in ("SeqTagger", "WDX4", "WDX10")] + [plt.Rectangle((0, 0), 1, 1, fc=ccol["in_panel_incorrect"], ec="0.4", lw=0.4), plt.Rectangle((0, 0), 1, 1, fc="white", ec="black", lw=0.4, hatch="////"), plt.Rectangle((0, 0), 1, 1, fc="white", ec="0.4", lw=0.4)]
ax.legend(h, names, ncol=G(3, 2), loc="lower left", bbox_to_anchor=(0.0, F(1.0, 1.08)), fontsize=F(7.2, 10), columnspacing=1.0, frameon=False, borderaxespad=0.2, handlelength=1.3); (None if NEW16 else ax.set_title(G("Differential classification of ground-truth reads (species)", "Differential classification of\nground-truth reads (species)"), loc="left", pad=F(TP, 62), fontsize=F(11, 13))); LET["A"] = ax.text(-0.36, 1.3, "A", transform=ax.transAxes, **LETKW)
# B, C, D
cmap = LinearSegmentedColormap.from_list("r", ["#FFFFFF", "#FDDBC7", "#EF8A62", "#B2182B"]); VMAX = 1.0
slots = {"SeqTagger": gs[0, 5:10], "WDX4": gs[1, 0:5], "WDX10": gs[1, 5:10]}; letters = {"SeqTagger": "B", "WDX4": "C", "WDX10": "D"}
for model, slot in slots.items():
    outer = slot.subgridspec(1, 2, wspace=0.1); lab = mm.PANEL_LABELS[mm.TOOL_OF_FC[mm.RUNS[model][0]]]
    for s_, scope in enumerate(("species", "IVT")):
        R = inpanel(model, scope); ax = fig.add_subplot(outer[0, s_]); AXES[(model, scope)] = ax; M = R.copy(); np.fill_diagonal(M, np.nan)
        ax.imshow(np.nan_to_num(np.clip(M, 0, VMAX)), cmap=cmap, vmin=0, vmax=VMAX, aspect="equal"); ax.set_anchor("N")
        for i in range(4):
            ax.add_patch(plt.Rectangle((i - 0.5, i - 0.5), 1, 1, fc="0.9", ec="white", lw=1.2))
            for j in range(4): ax.text(j, i, f"{R[i, j]:.1f}" if i == j else f"{R[i, j]:.2f}", ha="center", va="center", fontsize=F(10, 12), color=("white" if (i != j and R[i, j] > 0.6) else "black"))
        for j in range(5): ax.axvline(j - 0.5, color="white", lw=1.2); ax.axhline(j - 0.5, color="white", lw=1.2)
        ax.set_xticks(range(4)); ax.set_xticklabels(lab, fontsize=F(9, 11), rotation=(45 if model == "SeqTagger" else 0), ha=("right" if model == "SeqTagger" else "center"), rotation_mode="anchor"); ax.set_yticks(range(4)); ax.set_yticklabels(lab if s_ == 0 else [], fontsize=F(9, 11)); ax.tick_params(length=0); ax.grid(False)
        ax.set_title("species reads" if scope == "species" else "IVT reads", fontsize=F(10, 12), loc="center", color="0.25")
        if s_ == 0: ax.set_ylabel("True barcode", fontsize=F(10, 12)); ax.text(1.05, F(-0.3, -0.42) if model == "SeqTagger" else F(-0.19, -0.21), "Assigned barcode", transform=ax.transAxes, ha="center", fontsize=F(10, 12)); LET[letters[model]] = ax.text(-0.36, 1.3, letters[model], transform=ax.transAxes, **LETKW); PH.append(ax.text((1.05 if CENTRE else 0.0), 1.2, (model if NEW16 else f"{model}, published setting"), transform=ax.transAxes, fontsize=F(11, 13), va="bottom", ha=("center" if CENTRE else "left")))   # centred over the two matrices (1.05 = the centre used for "Assigned barcode")
    if model == "WDX10": ax.apply_aspect(); pos = ax.get_position(); cax = fig.add_axes([pos.x1 + 0.01, pos.y0, 0.011, pos.height]); sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, VMAX)); cb = fig.colorbar(sm, cax=cax); cb.set_label((lambda s: s.replace(", capped at 1", "").replace("assigned to another loaded\nbarcode (%)", "assigned to another\nloaded barcode (%)") if NEW16 else s)("Reads of the true barcode assigned\nto another loaded barcode (%), capped at 1" if not SWEEP else "Reads of the true barcode\nassigned to another loaded\nbarcode (%), capped at 1"), fontsize=F(8.5, 11)); cb.ax.tick_params(labelsize=F(8, 11))
# E
if not NEW16:
    ax = fig.add_subplot(gs[2, 0:6])
    for ri, fc in enumerate(mm.RUNS["SeqTagger"]):
        g = sw[(sw.fc == fc) & (sw.scope == "species")]; ax.plot(g.baseQ, g.off_panel_share_of_calls, color=mm.TOOL_COL["SeqTagger"], ls=mm.RUN_LS[ri], lw=1.8)
    ax.set_yscale("log")
    if NEW21: ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))   # plain 1, 0.01, 0.0001: the exponents of 10^x would print under 7 pt
    ax.set_ylabel("Off-panel share of assigned reads (%)" if not SWEEP else "Off-panel share of\nassigned reads (%)"); ax.set_xlabel("baseQ cutoff (≥ x)"); ax.axvline(50, color=mm.REF_GREY, ls=":", lw=1.2)
    ax2 = ax.twinx(); ax2.grid(False)
    for ri, fc in enumerate(mm.RUNS["SeqTagger"]):
        g = sw[(sw.fc == fc) & (sw.scope == "species")]; ax2.plot(g.baseQ, g.in_panel_retention, color="0.45", ls=mm.RUN_LS[ri], lw=1.2)
    ax2.set_ylabel("In-panel retention (%)", color="0.35"); ax2.set_ylim(0, 100); ax2.spines["right"].set_visible(True); ax2.tick_params(axis="y", colors="0.35")
    if NEW21: ax2.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "" if v == 0 else f"{v:g}"))   # no 0 at the corner, where it met the x axis's 80
    E_HANDLES = [Line2D([], [], color=mm.TOOL_COL["SeqTagger"], lw=1.8), Line2D([], [], color="0.45", lw=1.2), Line2D([], [], color="0.2", lw=1.2), Line2D([], [], color="0.2", lw=1.2, ls="--")]
    E_LABELS = ["off-panel share (left axis)", "in-panel retention (right axis)", "run 1", "run 2"]
    ax.legend([Line2D([], [], color=mm.TOOL_COL["SeqTagger"], lw=1.8), Line2D([], [], color="0.45", lw=1.2), Line2D([], [], color="0.2", lw=1.2), Line2D([], [], color="0.2", lw=1.2, ls="--")], ["off-panel share (left axis)", "in-panel retention (right axis)", "run 1", "run 2"], loc="lower left", bbox_to_anchor=(0.0, 1.0), fontsize=F(7.5, 10), ncol=4, frameon=False, borderaxespad=0.2)
    ax.set_xlim(34, 80); ax.set_title("SeqTagger: effect of the single baseQ cutoff", loc="left", pad=TP); axE = ax; LET["E"] = ax.text(-0.12, 1.2, "E", transform=ax.transAxes, **LETKW)
else:   # E and F, two plots, one y axis each, no titles; both in SeqTagger's colour, run 1 solid and run 2 dashed
    RK = [Line2D([], [], color=mm.TOOL_COL["SeqTagger"], lw=1.8, ls=mm.RUN_LS[0]), Line2D([], [], color=mm.TOOL_COL["SeqTagger"], lw=1.8, ls=mm.RUN_LS[1])]
    ax = fig.add_subplot(gs[2, 0:5]); axE = ax
    for ri, fc in enumerate(mm.RUNS["SeqTagger"]):
        g = sw[(sw.fc == fc) & (sw.scope == "species")]; ax.plot(g.baseQ, g.off_panel_share_of_calls, color=mm.TOOL_COL["SeqTagger"], ls=mm.RUN_LS[ri], lw=1.8)
    ax.set_yscale("log"); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylabel("Off-panel share of\nassigned reads (%)"); ax.set_xlabel("SeqTagger baseQ cutoff (≥ x)"); ax.axvline(50, color=mm.REF_GREY, ls=":", lw=1.2); ax.set_xlim(34, 80)
    ax.legend(RK, ["run 1", "run 2"], loc="lower left", fontsize=F(7.5, 10), frameon=False, borderaxespad=0.3, handlelength=2.4)
    LET["E"] = ax.text(-0.12, 1.2, "E", transform=ax.transAxes, **LETKW); LET["E"].set_y(1.05)
    axF = fig.add_subplot(gs[2, 5:10])
    for ri, fc in enumerate(mm.RUNS["SeqTagger"]):
        g = sw[(sw.fc == fc) & (sw.scope == "species")]; axF.plot(g.baseQ, g.in_panel_retention, color=mm.TOOL_COL["SeqTagger"], ls=mm.RUN_LS[ri], lw=1.8)
    axF.set_ylim(0, 100); axF.set_ylabel("In-panel retention (%)"); axF.set_xlabel("SeqTagger baseQ cutoff (≥ x)"); axF.axvline(50, color=mm.REF_GREY, ls=":", lw=1.2); axF.set_xlim(34, 80)
    axF.legend(RK, ["run 1", "run 2"], loc="lower left", fontsize=F(7.5, 10), frameon=False, borderaxespad=0.3, handlelength=2.4)
    LET["F"] = axF.text(-0.12, 1.05, "F", transform=axF.transAxes, **LETKW)
if NEW21:   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving)
    _sc, _raised = ps.enforce(fig, titles=PH); print(f"print sizes: scale x{_sc:.3f}, raised {_raised}")
fig.canvas.draw(); rend = fig.canvas.get_renderer(); inv = fig.transFigure.inverted()
def anchor(a, xy): return inv.transform(a.transAxes.transform(xy))
qA = axA.get_position(); axA.set_position([qA.x0, qA.y0, 0.9 * qA.width, qA.height]); fig.canvas.draw(); rend = fig.canvas.get_renderer()
bS, bI, dS, dI = AXES[("SeqTagger", "species")], AXES[("SeqTagger", "IVT")], AXES[("WDX10", "species")], AXES[("WDX10", "IVT")]
for a in (bS, bI, dS, dI): a.apply_aspect()
dxB = dS.get_position().x0 - bS.get_position().x0
for b_, d_ in ((bS, dS), (bI, dI)): q = b_.get_position(); b_.set_position([d_.get_position().x0, q.y0, q.width, q.height])
LET["B"].set_x(-0.36 - dxB / bS.get_position().width)                      # the letter stays in line with D's
BSH = 0.05 if NEW16 else 0.025   # further right, clear of A's "incorrect (%)" label
if SWEEP:
    for b_ in (bS, bI): q = b_.get_position(); b_.set_position([q.x0 + BSH, q.y0, q.width, q.height])
    LET["B"].set_x(LET["B"].get_position()[0] - BSH / bS.get_position().width)
def left_edge(a, *arts):
    return min(inv.transform((t.get_window_extent(rend).x0, 0))[0] for t in list(a.get_yticklabels()) + list(arts) if t.get_text())
cS, cI = AXES[("WDX4", "species")], AXES[("WDX4", "IVT")]
for a in (cS, cI, axE): a.apply_aspect()
xA_left = left_edge(axA); dxC = xA_left - left_edge(cS, cS.yaxis.label); dxE = xA_left - left_edge(axE, axE.yaxis.label)
moves = [(cS, dxC), (cI, dxC), (axE, dxE)]                                   # the twin axis of E shares E's position box and follows
for a, d_ in moves: q = a.get_position(); a.set_position([q.x0 + d_, q.y0, q.width, q.height])
xA = anchor(axA, (-0.36, 1.3))[0]
LET["C"].set_x(-0.36 + (xA - anchor(cS, (-0.36, 1.3))[0]) / cS.get_position().width)
LET["E"].set_x(-0.12 + (xA - anchor(axE, (-0.12, 1.2))[0]) / axE.get_position().width)
if NEW16:   # E spans C's two matrices; F starts where D's outer text starts and ends at D's right matrix
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    qE = axE.get_position(); axE.set_position([qE.x0, qE.y0, cI.get_position().x1 - qE.x0, qE.height])
    dxF = left_edge(dS, dS.yaxis.label) - left_edge(axF, axF.yaxis.label); qF = axF.get_position(); axF.set_position([qF.x0 + dxF, qE.y0, dI.get_position().x1 - (qF.x0 + dxF), qE.height])
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
if SWEEP and not NEW16:
    fig.canvas.draw(); rend = fig.canvas.get_renderer(); wl = axE.get_legend().get_window_extent(rend).width / fig.bbox.width
    q = axE.get_position(); axE.set_position([q.x0, q.y0, max(q.width, wl), q.height]); _efs = axE.get_legend().get_texts()[0].get_fontsize(); axE.get_legend().remove()
    if NEW21: axE.legend(E_HANDLES, E_LABELS, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=_efs, frameon=False, borderaxespad=0.2, columnspacing=1.6)   # two columns (in one row the entries ran together)
    else: axE.legend(E_HANDLES, E_LABELS, loc="lower left", bbox_to_anchor=(0.0, 1.0, 1.0, 0.1), mode="expand", ncol=4, fontsize=10, frameon=False, borderaxespad=0.2)
    LET["E"].set_x((xA - axE.get_position().x0) / axE.get_position().width)
    print(f"E widened from {q.width:.4f} to {axE.get_position().width:.4f} of the figure width (key {wl:.4f})")
# A's legend: first handle under the start of "SeqTagger" in the "SeqTagger / published threshold" tick label (two passes)
tl = axA.get_yticklabels()[1]; bbt = tl.get_window_extent(rend); tmp = fig.text(0, 0, "SeqTagger", fontsize=tl.get_fontsize()); wS = tmp.get_window_extent(rend).width; tmp.remove()
xS = inv.transform((bbt.x1 - wS, 0))[0]; legA = axA.get_legend(); qA = axA.get_position(); ax_x = (xS - qA.x0) / qA.width
if SWEEP: axA._left_title.set_x(ax_x)   # sweep: A's title starts with its key, under "SeqTagger" (at the larger size it ran into B's letter)
for _ in range(2):
    legA.set_bbox_to_anchor((ax_x, F(1.0, 1.08)), transform=axA.transAxes); fig.canvas.draw(); rend = fig.canvas.get_renderer()
    h0 = inv.transform((legA.legend_handles[0].get_window_extent(rend).x0, 0))[0]; ax_x += (xS - h0) / qA.width
if SWEEP:
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    def _xc(txt): bb = txt.get_window_extent(rend); return inv.transform(((bb.x0 + bb.x1) / 2, 0))[0]
    for m_, L_ in (("SeqTagger", "B"), ("WDX4", "C"), ("WDX10", "D")):
        a_ = AXES[(m_, "species")]; q = a_.get_position(); LET[L_].set_ha("center"); LET[L_].set_x((_xc(a_.yaxis.label) - q.x0) / q.width)
    xC = _xc(AXES[("WDX4", "species")].yaxis.label)
    for L_, a_ in (("A", axA), ("E", axE)): q = a_.get_position(); LET[L_].set_ha("center"); LET[L_].set_x((xC - q.x0) / q.width)
    if NEW16: q = axF.get_position(); LET["F"].set_ha("center"); LET["F"].set_x((_xc(AXES[("WDX10", "species")].yaxis.label) - q.x0) / q.width)
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    print("letter centres:", {k: round(_xc(v), 4) for k, v in LET.items()}, "| True barcode centres:", {m_: round(_xc(AXES[(m_, "species")].yaxis.label), 4) for m_ in ("SeqTagger", "WDX4", "WDX10")})
if NEW16:   # no titles: A's letter level with the top of its key
    fig.canvas.draw(); r_ = fig.canvas.get_renderer(); lb = axA.get_legend().get_window_extent(r_); ab = axA.get_window_extent(r_); LET["A"].set_va("top"); LET["A"].set_y((lb.y1 - ab.y0) / ab.height)
if NEW16:   # E and F moved up until the gap under the "Assigned barcode" labels of C and D is 0.035 of the figure height
    fig.canvas.draw(); r_ = fig.canvas.get_renderer()
    yb = min(inv.transform((0, t_.get_window_extent(r_).y0))[1] for a_ in (cS, dS) for t_ in a_.texts if t_.get_text() == "Assigned barcode")
    yt = max(inv.transform((0, LET[k_].get_window_extent(r_).y1))[1] for k_ in ("E", "F")); up = (yb - yt) - 0.035
    if up > 0:
        for a_ in (axE, axF): q = a_.get_position(); a_.set_position([q.x0, q.y0 + up, q.width, q.height])
    print(f"E and F moved up by {max(up, 0):.4f} of the figure height")
if NEW21 and not NEW16:   # A's and E's titles placed above their keys (measured), and A's and E's letters level with the top of their titles
    for ax_, L_ in ((axA, "A"), (axE, "E")):
        fig.canvas.draw(); r_ = fig.canvas.get_renderer(); lb = ax_.get_legend().get_window_extent(r_); ab = ax_.get_window_extent(r_); t_ = ax_._left_title
        ax_._set_title_offset_trans((lb.y1 - ab.y1) / fig.dpi * 72 + 0.3 * t_.get_fontsize() + 5)
        fig.canvas.draw(); r_ = fig.canvas.get_renderer(); top = t_.get_window_extent(r_).y1; ab = ax_.get_window_extent(r_)
        LET[L_].set_va("top"); LET[L_].set_y((top - ab.y0) / ab.height)
print(f"alignment: A width x0.9; B moved by {dxB:+.4f} to D's columns; C moved left by {-dxC:.4f} and E by {-dxE:.4f}; A legend handle at figure x = {xS:.4f}; letters C and E at {xA:.4f}")
if NEW21:   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving)
    _sc, _raised = ps.enforce(fig, titles=PH); print(f"print sizes: scale x{_sc:.3f}, raised {_raised}")
STEM = "Fig3_error_types" + ("_pre19nov" if PRE19 else "") + ("_presweep" if PRESWEEP else "") + ("_pre21nov" if SWEEP and PRE21 else "") + ("_pre16dec" if (NEW21 and not NEW16) else "") + ("_names_left" if (NEW16 and not CENTRE) else "")
fig.savefig(os.path.join(OUTD, STEM + ".png"), dpi=300, bbox_inches="tight"); fig.savefig(os.path.join(OUTD, STEM + ".pdf"), bbox_inches="tight"); print("wrote", STEM)
