"""Figure 4 (Fig4_calibration), "IVT normalisation of WarpDemuX cutoffs"."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mm_common as mm
import mm_calib as mc
plt = mm.style()
PRESWEEP = os.environ.get("FIG4_PRESWEEP", "0") == "1"; SWEEP = not PRESWEEP and os.environ.get("FIG4_PRE19NOV", "0") != "1"
if SWEEP: plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11})
import print_sizes as ps; PRE21 = os.environ.get("FIG4_PRE21NOV") == "1"; NEW21 = SWEEP and not mm.SPECIES_OLD and not PRE21   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving); FIG4_PRE21NOV=1 redraws the figure finalised that morning (to *_pre21nov)
if NEW21: ps.use_arial()
PRE22 = os.environ.get("FIG4_PRE22NOV") == "1"; NEW22 = NEW21 and not PRE22   # A without its "IVT normalisation" header (the legend names the schematic) and its box text at least 8 pt printed; FIG4_PRE22NOV=1 redraws the figure finalised that morning (to *_pre22nov)
PRE16 = os.environ.get("FIG4_PRE16DEC") == "1"; NEW16 = NEW22 and not PRE16   # no titles on B and C, no shared heading on D, D and E titled by the model name alone; FIG4_PRE16DEC=1 redraws the figure as finalised before (to *_pre16dec)
CD_UP = 0.03 if NEW16 else 0.0; A_DOWN = 0.02 if NEW16 else 0.0   # with the titles gone, the C/D and E rows move up and the schematic row down by these fractions of the figure height
PRE17 = os.environ.get("FIG4_PRE17DEC") == "1"; NEW17 = NEW16 and not PRE17   # the figure shorter (B and E 1.8 in, C and D 2.0 in, tighter gaps above and below B, E's key on one line, E's y-axis label reworded); FIG4_PRE17DEC=1 redraws the figure as finalised before (to *_pre17dec)
_ROWS = [1.736, 1.8, 2.0, 1.8]; _GAP = 1.127; _MEAN = sum(_ROWS) / 4
ELAB = "Error relative to the\npublished thresholds"
CENTRE = NEW17 and os.environ.get("FIG4_NAMES_LEFT") != "1"; TTL = (lambda a_: a_.title) if CENTRE else (lambda a_: a_._left_title)   # the model names of D and E centred over each plot (TTL: the title object that carries the name); FIG4_NAMES_LEFT=1 redraws the figure as finalised before (to *_names_left)
if NEW17: CD_UP += 0.016; A_DOWN += 0.012   # a little less room between A and B and between B and C/D
G = (lambda old, new: new) if NEW21 else (lambda old, new: old)
F = (lambda old, new: new) if SWEEP else (lambda old, new: old)
def LETTER(ax, letter, dx=-0.12, dy=1.06):
    if SWEEP: return ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left")
    mm.panel_letter(ax, letter, dx=dx, dy=dy)
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Patch
OUTD = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output"); os.makedirs(OUTD, exist_ok=True)
cmp_ = pd.read_csv(mm.TAB + "/T85_shipped_vs_rules_per_case.tsv", sep="\t"); dp = pd.read_csv(mm.TAB + "/T90_spikein_draws.tsv", sep="\t")
cubes = mm.load_cubes(); H, N = cubes["H"], cubes["N"]; SCOL = mm.SPECIES_COL if (SWEEP and not mm.SPECIES_OLD) else mm.SPECIES_COL_OCT25
# ---- tier data: the published thresholds and IVT normalisation at every tier, per sample-run
rows = []
for model in ("WDX4", "WDX10"):
    tiers = [(T, [int(round(mm.WDX4_CUTS[b][i] * 1000)) for b in mm.WDX_BC]) for i, T in enumerate(mm.WDX4_TIERS)] if model == "WDX4" else [(99.0, [int(round(mm.WDX10_CUTS[b] * 1000)) for b in mm.WDX_BC])]
    D = mc.Data(cubes, model)
    for fc in mm.RUNS[model]:
        SS = mm.suf(H[(model, fc, "species")].astype(float))
        P, Gd = mc.predict(D, fc, "abundance-corrected", "own run")                      # the module's prediction (evidence prior) and its guard
        for T, oq in tiers:
            rq = mc.select(P, Gd, T); met = mc.meets(P, rq, T)
            if any(x is None for x in rq): continue
            for b in range(4):
                rows.append(dict(model=model, fc=fc, tier=T, barcode=f"bc{int(mm.WDX_BC[b]):02d}", species=mm.SPECIES_COMMON[mm.SPECIES_AT[fc][b]],
                                 cutoff_shipped=oq[b] / 1000, cutoff_ivt=rq[b] / 1000, precision_shipped=100 * SS[b, b, oq[b]] / SS[:, b, oq[b]].sum(), precision_ivt=100 * SS[b, b, rq[b]] / SS[:, b, rq[b]].sum(),
                                 predicted_ivt=float(P[b][rq[b]]), met_ivt=bool(met[b])))
td = pd.DataFrame(rows); td["dev_shipped"] = td.precision_shipped - td.tier; td["dev_ivt"] = td.precision_ivt - td.tier
td.to_csv(os.path.join(OUTD, "Fig4_table_tiers.tsv"), sep="\t", index=False, float_format="%.4f")
sp = td.groupby(["model", "tier", "species"], as_index=False)[["precision_shipped", "precision_ivt"]].mean().merge(td.groupby(["model", "tier", "species"], as_index=False).met_ivt.all().rename(columns={"met_ivt": "met_all"}))
mad_all = td.assign(a_s=td.dev_shipped.abs(), a_i=td.dev_ivt.abs()).groupby(["model", "tier"], as_index=False)[["a_s", "a_i"]].mean()
mad_run = td.assign(a_s=td.dev_shipped.abs(), a_i=td.dev_ivt.abs()).groupby(["model", "tier", "fc"], as_index=False)[["a_s", "a_i"]].mean()
TIERS = [("WDX4", 97.0), ("WDX4", 98.0), ("WDX4", 99.0), ("WDX4", 99.5), ("WDX4", 99.9), ("WDX10", 99.0)]
X = {k: i + (0.4 if k[0] == "WDX10" else 0) for i, k in enumerate(TIERS)}; XL = ["97", "98", "99", "99.5", "99.9", "WDX10\n99"] if not SWEEP else ["WDX4\n97", "WDX4\n98", "WDX4\n99", "WDX4\n99.5", "WDX4\n99.9", "WDX10\n99"]   # sweep: each tier named with its model
SLOT = {"Arabidopsis": -0.24, "human": -0.08, "mouse": 0.08, "yeast": 0.24}; DX = 0.17
# ---- figure
fig = plt.figure(figsize=(11.2, ((sum(_ROWS) + 3 * _GAP) / 0.925 if NEW17 else F(12.2, 13.4))))
gs = fig.add_gridspec(4, 12, height_ratios=(_ROWS if NEW17 else [F(0.38, 0.62), 1.0, 0.8, 0.8]), hspace=(_GAP / _MEAN if NEW17 else 0.5), wspace=2.2, left=0.075, right=0.985, top=0.975, bottom=0.05)
# A schematic strip
ax = fig.add_subplot(gs[0, :]); ax.set_axis_off(); ax.grid(False); ax.set_xlim(0, 20); ax.set_ylim(0, 4); LET_A = LETTER(ax, "A", dx=-0.01, dy=1.0); AXA = ax
def box(x, y, w, h, text, fc="white", ec="0.4", fs=7.6, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08", fc=fc, ec=ec, lw=0.9)); ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else None, linespacing=1.25)
def arrow(x0, y0, x1, y1): ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=F(9, 12), lw=F(0.9, 1.1), color="0.3"))
if not SWEEP:
    IX, IW, SX, SW, OX, OW = 1.0, 3.2, 5.1, 5.2, 11.6, 7.2
    box(IX, 2.3, IW, 1.55, "IVT reads\nbarcode known by design", fc="0.93", bold=True, fs=7.4); box(IX, 0.3, IW, 1.55, "Species reads\nbarcode typically unknown", fc="0.93", bold=True, fs=7.4)
    box(SX, 2.3, SW, 1.55, "Measure transfer rates between barcodes,\nr(a→b), at every confidence cutoff", fs=7.8); box(SX, 0.3, SW, 1.55, "Solve in-panel sample proportions\nfrom the calls and rates at no cutoff", fs=7.8)
    box(OX, 0.7, OW, 2.75, "Predicted precision of each barcode at every cutoff\n= proportions × rates above the cutoff\n→ lowest cutoff per barcode reaching the target", ec="black", fs=8.0)
elif NEW22:
    FSB, PX, PY, AG = 13.5, 0.3, 0.16, 0.9                                        # text size; padding around the text and the gap between columns (data units: x 0.51 in, y 0.43 in)
    BT = {k: ax.text(0, 0, s, ha="center", va="center", fontsize=FSB, fontweight="bold" if b else None, linespacing=1.25) for k, (s, b) in {
        "ivt": ("IVT reads\nbarcode known\nby design", True), "sp": ("Species reads\nbarcode typically\nunknown", True),
        "rates": ("Measure transfer rates\nbetween barcodes, r(a→b),\nat every confidence cutoff", False), "solve": ("Solve in-panel sample\nproportions from the calls\nand rates at no cutoff", False),
        "out": ("Predicted precision of each barcode\nat every cutoff\n= proportions × rates above the cutoff\n→ lowest cutoff per barcode reaching the target", False)}.items()}
    fig.canvas.draw(); _r = fig.canvas.get_renderer(); _inv = ax.transData.inverted()
    def _ext(t): b = t.get_window_extent(_r); (x0, y0), (x1, y1) = _inv.transform([(b.x0, b.y0), (b.x1, b.y1)]); return x1 - x0, y1 - y0
    EX = {k: _ext(t) for k, t in BT.items()}
    IW = max(EX["ivt"][0], EX["sp"][0]) + 2 * PX; SW = max(EX["rates"][0], EX["solve"][0]) + 2 * PX; OW = EX["out"][0] + 2 * PX
    IX = 20 - 0.02 - (IW + AG + SW + AG + OW); SX = IX + IW + AG; OX = SX + SW + AG    # the output box ends at B's right edge (the axes' right; 0.02 = the boxes' pad)
    BH = max(EX[k][1] for k in ("ivt", "sp", "rates", "solve")) + 2 * PY; YL = 0.3; YU = YL + BH + 0.45; OH = max(2.75, EX["out"][1] + 2 * PY); YO = (YL + YU + BH) / 2 - OH / 2
    for k, (x, y, w, h, fc, ec) in {"ivt": (IX, YU, IW, BH, "0.93", "0.4"), "sp": (IX, YL, IW, BH, "0.93", "0.4"), "rates": (SX, YU, SW, BH, "white", "0.4"), "solve": (SX, YL, SW, BH, "white", "0.4"), "out": (OX, YO, OW, OH, "white", "black")}.items():
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08", fc=fc, ec=ec, lw=0.9, clip_on=False)); BT[k].set_position((x + w / 2, y + h / 2))
    _cU, _cL, _cO = YU + BH / 2, YL + BH / 2, YO + OH / 2
    arrow(IX + IW + 0.1, _cU, SX - 0.1, _cU); arrow(IX + IW + 0.1, _cL, SX - 0.1, _cL); arrow(SX + SW + 0.1, _cU - 0.12, OX - 0.1, _cO + 0.425); arrow(SX + SW + 0.1, _cL + 0.13, OX - 0.1, _cO - 0.425)
    LET_A.set_va("top"); LET_A.set_y((YU + BH + 0.02) / 4)                         # A's letter level with the top of the boxes
    print(f"A: boxes at {FSB} pt; columns {IX:.2f}+{IW:.2f}, {SX:.2f}+{SW:.2f}, {OX:.2f}+{OW:.2f} (axes 0 to 20); rows {YL:.2f} and {YU:.2f}, height {BH:.2f}; top {YU + BH:.2f} (axes top 4)")
else:   # sweep: the same words wrapped over three or four lines at 10.5 pt; the output box wider
    IX, IW, SX, SW, OX, OW = 1.0, 3.2, 5.1, 5.2, 11.2, 8.4
    box(IX, 2.3, IW, 1.55, "IVT reads\nbarcode known\nby design", fc="0.93", bold=True, fs=10.5); box(IX, 0.3, IW, 1.55, "Species reads\nbarcode typically\nunknown", fc="0.93", bold=True, fs=10.5)
    box(SX, 2.3, SW, 1.55, "Measure transfer rates\nbetween barcodes, r(a→b),\nat every confidence cutoff", fs=10.5); box(SX, 0.3, SW, 1.55, "Solve in-panel sample\nproportions from the calls\nand rates at no cutoff", fs=10.5)
    box(OX, 0.7, OW, 2.75, "Predicted precision of each barcode\nat every cutoff\n= proportions × rates above the cutoff\n→ lowest cutoff per barcode reaching the target", ec="black", fs=10.5)
if not NEW22: arrow(IX + IW + 0.1, 3.07, SX - 0.1, 3.07); arrow(IX + IW + 0.1, 1.07, SX - 0.1, 1.07); arrow(SX + SW + 0.1, 2.95, OX - 0.1, 2.5); arrow(SX + SW + 0.1, 1.2, OX - 0.1, 1.65)
if not NEW22: ax.set_title("IVT normalisation", loc="left", x=0.04)
# B per-species pairs, mean of the two runs
axB = fig.add_subplot(gs[1, :]); LET_B = LETTER(axB, "B", dx=-0.06, dy=F(1.04, 1.07))
for (model, T), x0 in X.items():
    for _, r in sp[(sp.model == model) & (sp.tier == T)].iterrows():
        xc = x0 + SLOT[r.species]; col = SCOL[r.species]
        axB.plot([xc - DX, xc + DX], [r.precision_shipped, r.precision_ivt], color=col, lw=0.9, alpha=0.6, zorder=2)
        axB.plot(xc - DX, r.precision_shipped, marker="o", ms=5.5, mfc="white", mec=col, mew=1.2, ls="", zorder=3); axB.plot(xc + DX, r.precision_ivt, marker="o", ms=5.5, mfc=col, mec=col, ls="", zorder=3)   # no mark for a request beyond reach here: S18 and the Table 1 footnote carry it
    axB.plot([x0 - 0.47, x0 + 0.47], [T, T], ":", color="0.25", lw=1.1, zorder=1)
axB.set_ylim(95, 100.05); (axB.set_yticks([95, 96, 97, 98, 99, 100]) if NEW17 else None); axB.set_ylabel("Achieved precision for species reads (%)" if not SWEEP else "Achieved precision\nfor species reads (%)"); (None if NEW16 else axB.set_title("Published thresholds against IVT-normalised cutoffs at the same target precision, per species (mean of the two runs)" if not SWEEP else "Published thresholds against IVT-normalised cutoffs at the same target precision,\nper species (mean of the two runs)", loc="left"))
axB.legend(handles=[Line2D([], [], marker="o", ls="", mfc=SCOL[s], mec=SCOL[s], ms=5.5, label=s.capitalize()) for s in SCOL] + [Line2D([], [], marker="o", ls="", mfc="white", mec="0.3", mew=1.2, ms=5.5, label="hollow: published threshold"), Line2D([], [], marker="o", ls="", color="black", ms=5.5, label="solid: IVT normalised"), Line2D([], [], ls=":", color="0.25", lw=1.1, label="target of the tier")],
           fontsize=F(7, 10), loc="lower right", ncol=3, columnspacing=1.0, handlelength=1.3, labelspacing=0.3)
# C two bars per tier, the two runs as markers
axC = fig.add_subplot(gs[2, 0:6]); LET_C = LETTER(axC, "C", dx=F(-0.13, -0.16), dy=1.08)
if SWEEP: _q = axC.get_position(); axC.set_position([_q.x0, _q.y0, _q.width - 0.035, _q.height])   # sweep: C a little narrower, its key clear of D's y title
for (model, T), x0 in X.items():
    ma = mad_all[(mad_all.model == model) & (mad_all.tier == T)].iloc[0]
    axC.bar(x0 - 0.1, ma.a_s, width=0.18, color="white", edgecolor="0.3", linewidth=1.3, zorder=3); axC.bar(x0 + 0.1, ma.a_i, width=0.18, color="0.3", edgecolor="0.3", linewidth=0.8, zorder=3)
    for _, r in mad_run[(mad_run.model == model) & (mad_run.tier == T)].iterrows():
        mk = mm.RUN_MARK[mm.RUNS[model].index(r.fc)]
        axC.plot(x0 - 0.1, r.a_s, marker=mk, ms=4.6, mfc="white", mec="0.2", mew=1.0, ls="", zorder=5); axC.plot(x0 + 0.1, r.a_i, marker=mk, ms=4.6, mfc="white", mec="0.2", mew=1.0, ls="", zorder=5)
axC.set_ylim(0, 1.45); axC.set_yticks([0, 0.25, 0.5, 0.75, 1.0, 1.25]); axC.set_ylabel("Mean absolute error\nfrom target (points)")
(None if NEW16 else axC.set_title("Mean error from the target", loc="left"))
axC.legend(handles=[Patch(facecolor="white", edgecolor="0.3", label="published thresholds"), Patch(facecolor="0.3", edgecolor="0.3", label="IVT normalised"), Line2D([], [], marker="o", ls="", mfc="white", mec="0.2", ms=4.6, label="run 1"), Line2D([], [], marker="^", ls="", mfc="white", mec="0.2", ms=4.6, label="run 2")], fontsize=F(6.8, 10), loc="upper right", ncol=2, columnspacing=1.0)
axC.set_xlabel("Target precision (%): WDX4 tiers; WDX10 setting at right" if not SWEEP else "Target precision (%)")
for a in (axB, axC):
    a.set_xticks(list(X.values())); a.set_xticklabels(XL, fontsize=(8.5 if a is axB else 7.5) if not SWEEP else 11); a.set_xlim(-0.6, 6.0); a.grid(axis="x", visible=False); a.axvline(4.7, color="0.8", lw=0.8)
# D one component from elsewhere: the replicate run supplies the rates or the sizes; equal shares as the published thresholds' assumption
CONF_ALL = {0: "both own run", 1: "rates from replicate run", 2: "rates from both runs pooled", 3: "sizes equal shares", 4: "sizes from IVT mixture", 5: "sizes from replicate run"}
SHOW = [0, 1, 5, 3]; LAB = ["both own run", "rates: replicate run", "proportions: replicate run", "proportions: equal"]
def mad_conf(D, fc, T, conf):
    other = mc.other(D.model, fc); src = {1: "other run", 2: "pooled"}.get(conf, "own run"); R0 = np.diag(D.rates(D.model, fc, "own run")[:, :, 0]); D.calls_override = None
    if conf == 3: Rf = D.rates(D.model, fc, "own run")[:, :, 0]; D.calls_override = {fc: Rf.sum(0) * D.species_calls(fc).sum() / Rf.sum()}
    if conf == 4: D.calls_override = {fc: D.nI[fc] * R0}                         # sizes = the IVT read counts (the read-off's implicit composition)
    if conf == 5:                                                                # sizes = the replicate run's composition, matched by species
        co = D.species_calls(other).sum(1); sp_fc = [mm.SPECIES_AT[fc][b] for b in range(4)]; sp_ot = [mm.SPECIES_AT[other][b] for b in range(4)]
        D.calls_override = {fc: np.array([co[sp_ot.index(s_)] for s_ in sp_fc])}
    P, Gd = mc.predict(D, fc, "abundance-corrected", src); ev = mc.evaluate(D, fc, mc.select(P, Gd, T)); D.calls_override = None
    d = np.array(ev["precision"]) - T; return float(np.mean(np.abs(d))), float(d.min())
PRE19 = os.environ.get("FIG4_PRE19NOV", "0") == "1"
if PRE19:
    Dm = {m: mc.Data(cubes, m) for m in ("WDX4", "WDX10")}; comp_rows = []; D_AXES = []
    for c_, T in enumerate((99.0, 99.5)):
        axD = fig.add_subplot(gs[2, 6 + 3 * c_:9 + 3 * c_])
        for conf, name in CONF_ALL.items():
            vals = []
            for m in Dm:
                for fc in Dm[m].runs:
                    v, worst = mad_conf(Dm[m], fc, T, conf); vals.append(v); comp_rows.append(dict(target=T, component=name, shown_in_figure=conf in SHOW, model=m, fc=fc, mean_abs_dev=v, worst_dev=worst))
            if conf in SHOW:
                k = SHOW.index(conf)
                for j, v in enumerate(vals): axD.plot(k, v, marker=mm.RUN_MARK[j % 2], ms=4.6, mfc="white", mec="0.2", mew=1.0, ls="", zorder=4)
                axD.plot([k - 0.22, k + 0.22], [np.mean(vals)] * 2, color="black", lw=2.0, zorder=5)
        shT = cmp_[(cmp_.setting == "original thresholds") & (cmp_.target == T)].groupby("model").deviation.apply(lambda x: x.abs().mean()).mean()
        axD.axhline(shT, color="0.55", lw=1.2); axD.axvline(1.5, ymax=1.0 / 1.45, color="0.85", lw=0.8); D_AXES.append(axD)
        axD.set_xticks(range(4)); axD.set_xticklabels(LAB, fontsize=F(7.2, 10.5), rotation=G(28, 40), ha="right", rotation_mode="anchor"); axD.set_xlim(-0.5, 3.5); axD.set_ylim(0, 1.45); axD.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); axD.tick_params(axis="y", labelsize=F(7.5, 11)); axD.grid(axis="x", visible=False); axD.spines["left"].set_bounds(0, 1.0); axD.spines["bottom"].set_bounds(-0.5, 3.5)
        axD.set_title(("Effect of each IVT normalisation input\n" if c_ == 0 else "\n") + f"target {T:g}% precision", fontsize=8.5, loc="left")
        if c_ == 0: mm.panel_letter(axD, "D", dx=-0.2, dy=1.24)
        if c_ == 1: axD.set_yticklabels([])
        if SWEEP and c_ == 1: AXD1 = axD; axD.patch.set_visible(False)   # sweep: transparent, so that the key centred across both plots shows over it
        if SWEEP and c_ == 0: axD.yaxis.label.set_y(0.5 / 1.45)   # sweep: the y title centred on the drawn axis (0 to 1.00), not the whole box (to 1.45)
else:
    # D at a 99% target, one panel per model with that model's published thresholds (the 99.5% panel set WDX10's
    # IVT-normalised runs against WDX4's published line alone); the table keeps both targets, computed in the same order as before
    Dm = {m: mc.Data(cubes, m) for m in ("WDX4", "WDX10")}; comp_rows = []; D_AXES = []; V = {}
    for T in (99.0, 99.5):
        for conf, name in CONF_ALL.items():
            for m in Dm:
                for fc in Dm[m].runs:
                    v, worst = mad_conf(Dm[m], fc, T, conf); V[(T, conf, m, fc)] = v; comp_rows.append(dict(target=T, component=name, shown_in_figure=conf in SHOW and T == 99.0, model=m, fc=fc, mean_abs_dev=v, worst_dev=worst))
    T = 99.0
    for c_, m in enumerate(("WDX4", "WDX10")):
        axD = fig.add_subplot(gs[2, 6 + 3 * c_:9 + 3 * c_])
        for k, conf in enumerate(SHOW):
            vals = [V[(T, conf, m, fc)] for fc in Dm[m].runs]
            for j, v in enumerate(vals): axD.plot(k, v, marker=mm.RUN_MARK[j], ms=4.6, mfc="white", mec="0.2", mew=1.0, ls="", zorder=4)
            axD.plot([k - 0.22, k + 0.22], [np.mean(vals)] * 2, color="black", lw=2.0, zorder=5)
        shT = cmp_[(cmp_.setting == "original thresholds") & (cmp_.target == T) & (cmp_.model == m)].deviation.abs().mean()
        axD.axhline(shT, color="0.55", lw=1.2); D_AXES.append(axD)
        axD.set_xticks(range(4)); axD.set_xticklabels(LAB, fontsize=F(7.2, 10.5), rotation=G(28, 40), ha="right", rotation_mode="anchor"); axD.set_xlim(-0.5, 3.5); axD.set_ylim(0, 1.45); axD.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); axD.tick_params(axis="y", labelsize=F(7.5, 11)); axD.grid(axis="x", visible=False); axD.spines["left"].set_bounds(0, 1.0); axD.spines["bottom"].set_bounds(-0.5, 3.5)
        axD.set_title(((("Effect of each IVT normalisation input\n" if c_ == 0 else "\n")) if not SWEEP else "") + (m if NEW16 else G(f"{m}, target 99% precision", f"{m},\ntarget 99% precision")), fontsize=F(8.5, 12), loc=("center" if CENTRE else "left"), **({"y": 1 - 0.1 / (axD.get_position().height * fig.get_size_inches()[1])} if NEW21 else {}))   # D's titles 0.1 in lower   # sweep: the shared heading is placed separately, centred over both
        if c_ == 0: LET_D = LETTER(axD, "D", dx=F(-0.2, -0.3), dy=F(1.24, 1.3)); AXD0 = axD; axD.set_ylabel("Mean absolute error\nfrom target (points)", fontsize=F(8.5, 12))
        if c_ == 1: axD.set_yticklabels([])
        if SWEEP and c_ == 1: AXD1 = axD; axD.patch.set_visible(False)   # sweep: transparent, so that the key centred across both plots shows over it
        if SWEEP and c_ == 0: axD.yaxis.label.set_y(0.5 / 1.45)   # sweep: the y title centred on the drawn axis (0 to 1.00), not the whole box (to 1.45)
if SWEEP:
    _q0, _q1 = D_AXES[0].get_position(), D_AXES[1].get_position()
    D_AXES[0].set_position([_q0.x0 + 0.03, _q0.y0, _q0.width - 0.015, _q0.height]); D_AXES[1].set_position([_q1.x0 + 0.015, _q1.y0, _q1.width - 0.015, _q1.height])
# shared legend across the top of the two D panels, in the space above the data (y ticks stop at 1.0; the axis still runs to 1.45 to match C)
p0, p1 = D_AXES[0].get_position(), D_AXES[1].get_position()
if SWEEP: D_AXES[0].legend(handles=[Line2D([], [], marker="o", ls="", mfc="white", mec="0.2", ms=5.5, mew=1.0, label="run 1"), Line2D([], [], marker="^", ls="", mfc="white", mec="0.2", ms=5.5, mew=1.0, label="run 2"), Line2D([], [], color="0.55", lw=1.6, label="published thresholds")],
                           loc="lower center", bbox_to_anchor=(((p0.x0 + p1.x1) / 2 - p0.x0) / p0.width, 1.04 / 1.45), ncol=3, fontsize=10, frameon=False, columnspacing=1.0, handlelength=1.6, handletextpad=0.5, borderaxespad=0)   # under the 1.00 line, into the right plot's space
else: fig.legend(handles=([Line2D([], [], color="black", lw=2.2, label="mean of the four model-runs")] if PRE19 else []) + [Line2D([], [], marker="o", ls="", mfc="white", mec="0.2", ms=5.5, mew=1.0, label="run 1"), Line2D([], [], marker="^", ls="", mfc="white", mec="0.2", ms=5.5, mew=1.0, label="run 2"), Line2D([], [], color="0.55", lw=1.6, label="published thresholds")],
           loc="upper center", bbox_to_anchor=((p0.x0 + p1.x1) / 2, p0.y1 - 0.004), ncol=4, fontsize=F(7.6, 10), frameon=False, columnspacing=1.0, handlelength=1.6, handletextpad=0.5)
pd.DataFrame(comp_rows).to_csv(os.path.join(OUTD, "Fig4_table_components.tsv"), sep="\t", index=False, float_format="%.4f")
# E how many IVT reads: at each depth, each draw's distance from the target divided by the published thresholds' distance in the same run (T90, equal
# draws per sample); both runs pooled with equal weight; band = 5th to 95th percentile, black median, draws outside the band as translucent dots;
# the line at 1 is the published thresholds, so the band's top below it means 95% of draws landed closer than the published thresholds of their run
dr = pd.read_csv(mm.TAB + "/T90_spikein_draws.tsv", sep="\t"); rec = pd.read_csv(mm.TAB + "/T90_spikein_recommendation.tsv", sep="\t")
dr = dr[(dr.target == 99.0) & dr.returned & (dr.rule == "abundance-corrected")].copy()
ship = {(r.model, r.fc): r.shipped_mad for _, r in rec[(rec.rule == "abundance-corrected") & (rec.target == 99.0)].drop_duplicates(["model", "fc"]).iterrows()}
dr["ratio"] = [r.mean_abs_dev / ship[(r.model, r.fc)] for r in dr.itertuples()]
E_SIZES = [250, 500, 1000, 2000, 4000, 8000]; EW = 0.07; depth_rows = []
for c_, model in enumerate(("WDX4", "WDX10")):
    axE = fig.add_subplot(gs[3, 6 * c_:6 * c_ + 6]); col = mm.TOOL_COL[model]
    for size in E_SIZES:
        vals = dr[(dr.model == model) & (dr["size"] == size)].ratio.to_numpy(); lo, hi = np.percentile(vals, [5, 95]); med = np.median(vals)
        axE.fill_between([size * 10 ** -EW, size * 10 ** EW], lo, hi, color=col, alpha=0.4, lw=0, zorder=3); axE.plot([size * 10 ** -EW, size * 10 ** EW], [med, med], color="black", lw=1.6, zorder=5)
        out = vals[(vals > hi) | (vals < lo)]; axE.plot(np.full(len(out), size), out, ls="", marker="o", ms=3.6, mfc=col, mec="none", alpha=0.45, zorder=2)
        depth_rows.append(dict(model=model, target=99.0, size=size, n_draws=len(vals), p5=lo, median=med, p95=hi, share_below_1=float(np.mean(vals < 1)), band_top_below_shipped=bool(hi < 1)))
    axE.axhline(1, color="0.3", ls="--", lw=1.2, zorder=1)
    axE.set_ylim(0, 2.6); (axE.set_yticks([0, 0.5, 1.0, 1.5, 2.0, 2.5]) if NEW17 else None); axE.set_xscale("log"); axE.set_xlim(190, 10500); axE.set_xticks(E_SIZES); axE.set_xticklabels(["250", "500", "1k", "2k", "4k", "8k"]); axE.minorticks_off()
    axE.set_xlabel("IVT reads per sample"); axE.set_title((model if NEW16 else f"IVT reads per sample, {model}, target 99%"), loc=("center" if CENTRE else "left"))
    if c_ == 0: axE.set_ylabel((ELAB if NEW17 else ("Error from the target as a fraction\nof the published thresholds' error" if not SWEEP else "Error from the target\nas a fraction of the\npublished thresholds' error"))); LET_E = LETTER(axE, "E", dx=F(-0.13, -0.16), dy=1.10); AXE0 = axE
    if c_ == 1: AXE1 = axE; axE.set_yticklabels([]); axE.legend(handles=[Patch(facecolor=col, alpha=0.4, label="5th to 95th percentile of draws"), Line2D([], [], color="black", lw=1.6, label="median"), Line2D([], [], marker="o", ls="", mfc="0.5", mec="none", alpha=0.5, ms=4, label="draws outside the band"), Line2D([], [], color="0.3", ls="--", lw=1.2, label="published thresholds")], fontsize=F(6.6, 10), loc="upper right", ncol=2, columnspacing=1.0)
pd.DataFrame(depth_rows).to_csv(os.path.join(OUTD, "Fig4_table_depth.tsv"), sep="\t", index=False, float_format="%.3f")
if NEW21:   # sizes raised before the layout below, which measures the text
    _sc, _raised = ps.enforce(fig); print(f"print sizes (before layout): scale x{_sc:.3f}, raised {_raised}")
if SWEEP:
    _r = AXE1.get_position(); AXE1.set_position([_r.x0 + 0.02, _r.y0, _r.width, _r.height])
    fig.canvas.draw(); _wl = AXE1.get_legend().get_window_extent(fig.canvas.get_renderer()).width / fig.bbox.width
    _dw = max(0.01, _wl + 0.02 - AXE1.get_position().width) if not NEW21 else 0.0   # E's key goes below the plots, so no widening for it
    for _a in (AXE0, AXE1): _q = _a.get_position(); _a.set_position([_q.x0, _q.y0, _q.width + _dw, _q.height])
    print(f"E: key {_wl:.4f} of the width; both plots widened by {_dw:.4f}")
# a little more room between the C/D row and E: the E axes moved down by 3% of the figure height; tight bbox absorbs it
for a in [a_ for a_ in fig.axes if a_.get_subplotspec() is not None and a_.get_subplotspec().rowspan.start == 3]:
    q = a.get_position(); a.set_position([q.x0, q.y0 - F(0.03, 0.04), q.width, q.height])
if SWEEP:   # B's two-line tick labels and D's three-line title need more room: the C/D and E rows a further 2.5% of the height lower
    for a in [a_ for a_ in fig.axes if a_.get_subplotspec() is not None and a_.get_subplotspec().rowspan.start in (2, 3)]:
        q = a.get_position(); a.set_position([q.x0, q.y0 - 0.025 + CD_UP, q.width, q.height])
# slightly less room between A and B: the schematic row moved down by 3% of the figure height
for a in [a_ for a_ in fig.axes if a_.get_subplotspec() is not None and a_.get_subplotspec().rowspan.start == 0]:
    q = a.get_position(); a.set_position([q.x0, q.y0 - 0.03 - A_DOWN, q.width, q.height])
if SWEEP:   # D's letter level with C's; A, B and C in line with E's (the leftmost), one column of letters as in Figures 2 and 3
    _pe = AXE0.get_position(); _xE = _pe.x0 + LET_E.get_position()[0] * _pe.width
    for _L, _a in ((LET_A, AXA), (LET_B, axB), (LET_C, axC)): _p = _a.get_position(); _L.set_x((_xE - _p.x0) / _p.width)
    fig.canvas.draw(); _r = fig.canvas.get_renderer(); _inv = fig.transFigure.inverted()   # D's shared heading centred over its two subtitles, one blank line above them
    _bl, _br = TTL(AXD0).get_window_extent(_r), TTL(AXD1).get_window_extent(_r)
    _xc = _inv.transform(((_bl.x0 + _br.x1) / 2, 0))[0]; _yt = _inv.transform((0, max(_bl.y1, _br.y1)))[1] + 12 * 1.25 / 72 / fig.get_size_inches()[1]
    D_SHARED = None if NEW16 else fig.text(_xc, _yt, "Effect of each IVT normalisation input", ha="center", va="bottom", fontsize=G(12, AXD0._left_title.get_fontsize()))
    fig.canvas.draw(); _ytop = _inv.transform((0, (max(_bl.y1, _br.y1) if NEW16 else D_SHARED.get_window_extent(fig.canvas.get_renderer()).y1)))[1]
    for _L, _a in ((LET_C, axC), (LET_D, AXD0)): _p = _a.get_position(); _L.set_va("top"); _L.set_y((_ytop - _p.y0) / _p.height)   # C's and D's letters level with the top of D's shared heading
if NEW21:   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving)
    ps.enforce(fig, titles=([] if NEW16 else [D_SHARED]))   # sizes final before the gap is measured
    fig.canvas.draw(); _r = fig.canvas.get_renderer()   # E lower, so that D's angled labels clear the title of E's right plot
    _dbot = min(t.get_window_extent(_r).y0 for a in D_AXES for t in a.get_xticklabels() if t.get_text()); _etop = max(TTL(a).get_window_extent(_r).y1 for a in (AXE0, AXE1))
    _gap = (_dbot - _etop) / fig.dpi; _dy = max(0.1, 0.2 - _gap)
    for a in (AXE0, AXE1): q = a.get_position(); a.set_position([q.x0, q.y0 - _dy / fig.get_size_inches()[1], q.width, q.height])
    print(f"E moved down {_dy:.2f} in (D's labels were {_gap:.2f} in above E's titles)")
    _leg = AXE1.get_legend(); _hE, _lE, _fE = _leg.legend_handles, [t.get_text() for t in _leg.get_texts()], _leg.get_texts()[0].get_fontsize(); _leg.remove()   # E's key below its two plots (in the right plot it covered the 250-read box)
    fig.canvas.draw(); _r = fig.canvas.get_renderer(); _yb = min(a.xaxis.label.get_window_extent(_r).y0 for a in (AXE0, AXE1)); _FH = fig.bbox.height
    fig.legend(handles=_hE, labels=_lE, loc="upper center", bbox_to_anchor=(0.5 * (AXE0.get_position().x0 + AXE1.get_position().x1), (_yb - 0.06 * fig.dpi) / _FH), ncol=(4 if NEW17 else 2), fontsize=_fE, frameon=False, columnspacing=2.0)
    _sc, _raised = ps.enforce(fig, titles=([] if NEW16 else [D_SHARED])); print(f"print sizes: scale x{_sc:.3f}, raised {_raised}")
    if NEW22: _bp = min(t.get_fontsize() for t in BT.values()) * _sc; print(f"A's box text prints at {_bp:.2f} pt"); assert _bp >= 8.0 - 1e-9, "A's box text under 8 pt printed: raise FSB"
STEM = "Fig4_calibration" + ("_names_left" if (NEW17 and not CENTRE) else "") + ("_pre17dec" if (NEW16 and PRE17) else "") + ("_pre16dec" if (NEW22 and PRE16) else "") + ("_pre22nov" if NEW21 and PRE22 else "") + ("_pre21nov" if SWEEP and not mm.SPECIES_OLD and PRE21 else "") + ("_pre19nov" if PRE19 else "") + ("_presweep" if PRESWEEP else "") + ("_oldspecies" if SWEEP and mm.SPECIES_OLD else "")
fig.savefig(os.path.join(OUTD, STEM + ".png"), dpi=300, bbox_inches="tight"); fig.savefig(os.path.join(OUTD, STEM + ".pdf"), bbox_inches="tight"); print("wrote", STEM)
