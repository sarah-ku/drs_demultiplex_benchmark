"""Supplementary Figure 8, "Checks of IVT normalisation's inputs and predictions"."""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mm_common as mm, mm_calib as mc; __import__("os").makedirs(mm.OUT, exist_ok=True)
def save_table(df, name):
    path = os.path.join(mm.ROOT, "data", "supplementary", name + "_80pct.tsv")   # the reference tables the 3 x 3 figure checks against
    if G3: assert df.to_csv(sep="\t", index=False, float_format="%.6g") == open(path).read(), f"{name} differs from the existing table"; return   # the mock writes no table
    df.to_csv(os.path.join(mm.OUT, name + "_80pct.tsv"), sep="\t", index=False, float_format="%.6g")
plt = mm.style()
from matplotlib.lines import Line2D
cubes = mm.load_cubes(); per = pd.read_csv(mm.TAB + "/T60_calibration_per_sample.tsv", sep="\t")
KL = os.environ.get("S8_KL", "model")
GRID = os.environ.get("S8_GRID", "2x4"); G6 = GRID == "2x3"; G3 = GRID in ("3x3", "2x3")
assert GRID in ("2x4", "3x3", "2x3") and not (G3 and KL == "species")
PRE25 = os.environ.get("S8_PRE25NOV") == "1"
PRE21 = os.environ.get("S8_PRE21NOV") == "1"; NEW = G3 and not PRE21
NEW17 = G6 and NEW and os.environ.get("S8_PRE17DEC") != "1"   # plot titles removed, the model names of D and E kept (header)
assert not (G6 and (PRE21 or PRE25)), "S8_PRE21NOV and S8_PRE25NOV redraw versions of the 3 x 3 (S8_GRID=3x3)"   # the 3 x 3 layout only: Arial, nothing under 7 pt and titles at least 8 pt printed; S8_PRE21NOV=1 redraws the finalised figure byte for byte (to *_pre21nov)
if NEW: plt.rcParams.update({"font.family": "Arial", "font.size": 12, "axes.titlesize": 14, "axes.labelsize": 13, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12})
FS = (lambda old, new: new) if NEW else (lambda old, new: old)
LETTERS = []
def LETTER(ax, letter):
    if not letter: return                                                       # a panel not in the 2 x 3 (drawn on the unsaved figure)
    if not NEW: return mm.panel_letter(ax, letter, dx=-0.22)
    t_ = ax.text(-0.3, 1.06, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left"); LETTERS.append((ax, t_))
def ALIGN_LETTERS(fig):   # each row's letters level with the top of the row's highest title
    fig.canvas.draw(); r = fig.canvas.get_renderer(); rows_ = {}
    for ax, t_ in LETTERS: rows_.setdefault(round(ax.get_position().y1, 3), []).append((ax, t_))
    for items in rows_.values():
        _tops = [tt.get_window_extent(r).y1 for ax, _ in items for tt in (ax.title, ax._left_title, ax._right_title) if tt.get_text()]
        if not _tops: continue   # a row with no titles: its letters stay where LETTER put them
        top = max(_tops)
        for ax, t_ in items: t_.set_va("top"); t_.set_y(ax.transAxes.inverted().transform((0, top))[1])
if G6:   # six panels in the order the Results cite them; rows, axes and gaps the same size in inches as the 3 x 3's
    _AX = 8.36 * (0.946 - 0.084) / 2.6; _GAP = 1.25; _TOP = 0.3; _BOT = 0.084 * 8.36; _H = 2 * _AX + _GAP + _TOP + _BOT
    fig = plt.figure(figsize=(11.2, (_H if NEW17 else 8.36))); gs = fig.add_gridspec(2, 3, hspace=(_GAP / _AX if NEW17 else 0.6), wspace=0.66, left=0.09, right=0.99, top=(1 - _TOP / _H if NEW17 else 0.946), bottom=(_BOT / _H if NEW17 else 0.084))
    POS = dict(rates=(0, 0, "A"), prop=(0, 1, "B"), chosen=(0, 2, "C"), WDX4=(1, 0, "D"), WDX10=(1, 1, "E"), runs=(1, 2, "F"))
elif G3:
    fig = plt.figure(figsize=FS((12.0, 12.5), (11.2, 12.8))); gs = fig.add_gridspec(3, 3, hspace=FS(0.5, 0.6), wspace=FS(0.42, 0.66), left=FS(0.07, 0.09), right=0.99, top=0.965, bottom=0.055)
    POS = dict(rates=(0, 0, "A"), runs=(0, 1, "B"), own=(0, 2, "C"), prop=(1, 0, "D"), source=(1, 1, "E"), chosen=(1, 2, "F"), WDX4=(2, 0, "G"), WDX10=(2, 1, "H"), run=(2, 2, "I"))
else:
    fig = plt.figure(figsize=(16.4, 8.6)); gs = fig.add_gridspec(2, 4, hspace=0.62, wspace=0.42, left=0.05, right=0.99, top=0.95, bottom=0.1)
    POS = dict(rates=(0, 0, "A"), own=(0, 1, "B"), prop=(0, 2, "C"), source=(0, 3, "D"), chosen=(1, 0, "E"), WDX4=(1, 1, "F"), WDX10=(1, 2, "G"), run=(1, 3, "H"))
AXES = {}
def panel(key):
    if key not in POS: AXES[key] = plt.figure(figsize=(3.7, 4.0)).add_subplot(111); return AXES[key], ""   # 2 x 3: a dropped panel, computed and checked but not saved
    r, c, letter = POS[key]; AXES[key] = fig.add_subplot(gs[r, c]); return AXES[key], letter
LIM = (0.01, 3); TICKS = [0.01, 0.03, 0.1, 0.3, 1, 3]                       # the 3 x 3 mock: A and B on the same axes (as the two-panel mock, formerly S16, now panel B)
def rate_axes(ax):
    ax.plot(LIM, LIM, color=mm.REF_GREY, ls=":", lw=1.2, zorder=1); ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(*LIM); ax.set_ylim(*LIM); ax.minorticks_off()
    ax.set_xticks(TICKS); ax.set_xticklabels([f"{t:g}" for t in TICKS]); ax.set_yticks(TICKS); ax.set_yticklabels([("" if (NEW and t == TICKS[0]) else f"{t:g}") for t in TICKS])   # new: no y label at the corner, where the two 0.01 labels met
ax, L = panel("rates"); rows_a, rows_b = [], []
for model in ("WDX4", "WDX10"):
    Dm = mc.Data(cubes, model)
    for fc in Dm.runs:
        KI = Dm.I[fc].sum(2); KS = Dm.S[fc].sum(2); rI = 100 * KI / KI.sum(1)[:, None]; rS = 100 * KS / KS.sum(1)[:, None]
        for a in range(4):
            rows_b.append(dict(model=model, fc=fc, sample=mm.SPECIES_AT[fc][a], ivt_own_share=rI[a, a], species_own_share=rS[a, a], ivt_in_panel_calls=KI[a].sum(), species_in_panel_calls=KS[a].sum()))
            for b in range(4):
                if a != b: rows_a.append(dict(model=model, fc=fc, true_index=a, called_index=b, ivt_rate=rI[a, b], species_rate=rS[a, b], ivt_reads=KI[a, b], species_reads=KS[a, b]))
A_ = pd.DataFrame(rows_a); B_ = pd.DataFrame(rows_b); save_table(A_, "S8_A_transfer_rates_inpanel"); save_table(B_, "S8_B_own_share_inpanel")
for model in ("WDX4", "WDX10"):
    x = A_[A_.model == model]; ax.scatter(x.ivt_rate, x.species_rate, s=26, color=mm.TOOL_COL[model], edgecolor="white", linewidth=0.4, label=model, zorder=3)
if G3: assert A_.ivt_rate.min() > LIM[0] and A_.species_rate.min() > LIM[0] and max(A_.ivt_rate.max(), A_.species_rate.max()) < LIM[1]; rate_axes(ax)   # equality only
else:
    ax.plot([0.02, 3], [0.02, 3], color=mm.REF_GREY, ls=":", lw=1.2); ax.plot([0.02, 3], [0.04, 6], color="0.75", ls=":", lw=0.8); ax.plot([0.04, 3], [0.02, 1.5], color="0.75", ls=":", lw=0.8)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.02, 3); ax.set_ylim(0.02, 3)
ax.set_xlabel("Rate on IVT reads\n(%, per in-panel call)"); ax.set_ylabel("Rate on species reads\n(%, per in-panel call)")
(None if NEW17 else ax.set_title(FS("Reads assigned to another barcode", "Reads assigned to\nanother barcode"), loc="left")); ax.legend(fontsize=FS(7.5, 12), loc="upper left"); LETTER(ax, L)
if G3:
    # B (the 3 x 3 mock only; Supplementary Figure 16's run panel): the same rates on the IVT reads, run 1 against run 2, per model and ordered
    # barcode pair; between the runs the barcodes exchange their samples (and IVT molecules) in pairs. Points only, as A (no intervals, see the
    # header); counting noise = chi-square on the 2 x 2 counts, P >= 0.01 (as sfig_S16_tables_aln80.py in the working project, which built the two-panel mock now in panel B), printed for the legend
    from scipy.stats import chi2_contingency
    ax, L = panel("runs"); rows_r = []
    for model in ("WDX4", "WDX10"):
        Dm = mc.Data(cubes, model); assert list(Dm.runs) == ["FC1", "FC4"]
        C1, C2 = (Dm.I[fc].sum(2).astype(float) for fc in Dm.runs)
        for a in range(4):
            for b in range(4):
                if a == b: continue
                k1, n1, k2, n2 = C1[a, b], C1[a].sum(), C2[a, b], C2[a].sum()
                rows_r.append(dict(model=model, pair=f"bc{mm.WDX_BC[a]:02d}>bc{mm.WDX_BC[b]:02d}", run1_rate=100 * k1 / n1, run2_rate=100 * k2 / n2, run1_reads=int(k1), run2_reads=int(k2),
                                   run1_calls=int(n1), run2_calls=int(n2), p=chi2_contingency(np.array([[k1, n1 - k1], [k2, n2 - k2]]), correction=False)[1]))
    Rr = pd.DataFrame(rows_r)
    s16 = pd.read_csv(os.path.join(mm.ROOT, "data", "supplementary", "S8_two_panel_mock_rates.tsv"), sep="\t"); s16 = s16[s16.panel == "A between runs"]
    mg = Rr.merge(s16, left_on=["model", "pair"], right_on=["group", "pair"])
    assert len(mg) == 24 and (mg.run1_reads == mg.x_reads).all() and (mg.run2_reads == mg.y_reads).all() and (mg.run1_calls == mg.x_calls).all() and (mg.run2_calls == mg.y_calls).all() \
        and np.allclose(mg.run1_rate, mg.x_rate, rtol=1e-5) and np.allclose(mg.run2_rate, mg.y_rate, rtol=1e-5) and np.allclose(mg.p_x, mg.p_y, rtol=1e-4), "B differs from the two-panel mock (panel B)"
    assert min(Rr.run1_rate.min(), Rr.run2_rate.min()) > LIM[0] and max(Rr.run1_rate.max(), Rr.run2_rate.max()) < LIM[1], "a point leaves the axes"
    for model in ("WDX4", "WDX10"):                                               # drawn in A's order and style
        g = Rr[Rr.model == model]; ax.scatter(g.run1_rate, g.run2_rate, s=26, color=mm.TOOL_COL[model], edgecolor="white", linewidth=0.4, zorder=3)
    rate_axes(ax); ax.set_xlabel("Rate on IVT reads, run 1\n(%, per in-panel call)"); ax.set_ylabel("Rate on IVT reads, run 2\n(%, per in-panel call)")
    (None if NEW17 else ax.set_title(FS("IVT reads assigned to another barcode", "IVT reads assigned to\nanother barcode"), loc="left")); LETTER(ax, L)
    for name, x, y, grp in (("A species / IVT", A_.ivt_rate, A_.species_rate, A_.model), ("B run 2 / run 1", Rr.run1_rate, Rr.run2_rate, Rr.model)):   # for the legend
        for m_ in ("all", "WDX4", "WDX10"):
            s = np.ones(len(x), bool) if m_ == "all" else (grp == m_).to_numpy(); q = (y / x).to_numpy()[s]
            print(f"{name} {m_}: median ratio {np.median(q):.3f}, IQR {np.quantile(q, .25):.3f}-{np.quantile(q, .75):.3f}, range {q.min():.3f}-{q.max():.3f}, n {s.sum()}")
    for m_, g in Rr.groupby("model", sort=False):
        print(f"B {m_}: within counting noise {(g.p >= 0.01).sum()} of {len(g)}; beyond:", "; ".join(f"{r.pair} {r.run1_rate:.2f} vs {r.run2_rate:.2f}%" for r in g[g.p < 0.01].itertuples()),
              f"; misassigned IVT reads {min(g.run1_reads.min(), g.run2_reads.min())}-{max(g.run1_reads.max(), g.run2_reads.max())}")
    rows_t = []                                                                   # A's counting-noise test: IVT against species reads of the same barcode and run
    for model in ("WDX4", "WDX10"):
        Dm = mc.Data(cubes, model)
        for fc in Dm.runs:
            KI = Dm.I[fc].sum(2).astype(float); KS = Dm.S[fc].sum(2).astype(float)
            for a in range(4):
                for b in range(4):
                    if a == b: continue
                    ki, ni, ks, ns = KI[a, b], KI[a].sum(), KS[a, b], KS[a].sum()
                    rows_t.append(dict(model=model, fc=fc, sample=mm.SPECIES_COMMON[mm.SPECIES_AT[fc][a]], pair=f"bc{mm.WDX_BC[a]:02d}>bc{mm.WDX_BC[b]:02d}", ivt_reads=int(ki), species_reads=int(ks),
                                       ratio=(ks / ns) / (ki / ni), p=chi2_contingency(np.array([[ki, ni - ki], [ks, ns - ks]]), correction=False)[1]))
    At = pd.DataFrame(rows_t); assert np.allclose(At.ratio.to_numpy(), (A_.species_rate / A_.ivt_rate).to_numpy()), "A's test rows out of step with A"
    print(f"A: within counting noise {(At.p >= 0.01).sum()} of {len(At)} (" + ", ".join(f"{m_} {(g.p >= 0.01).sum()} of {len(g)}" for m_, g in At.groupby("model", sort=False)) + ")"
          f"; misassigned IVT reads {At.ivt_reads.min()}-{At.ivt_reads.max()}, species reads {At.species_reads.min()}-{At.species_reads.max()}; beyond:")
    print(At[At.p < 0.01].sort_values("p")[["model", "fc", "sample", "pair", "ivt_reads", "species_reads", "ratio", "p"]].round(4).to_string(index=False))
ax, L = panel("own")
for model in ("WDX4", "WDX10"):
    x = B_[B_.model == model]; ax.scatter(x.ivt_own_share, x.species_own_share, s=30, color=mm.TOOL_COL[model], edgecolor="white", linewidth=0.4, zorder=3)
ax.plot([95.5, 100], [95.5, 100], color=mm.REF_GREY, ls=":", lw=1.2); ax.set_xlim(95.5, 100); ax.set_ylim(95.5, 100)
ax.set_xlabel("Own-barcode share, IVT reads\n(%, per in-panel call)"); ax.set_ylabel("Own-barcode share, species reads\n(%, per in-panel call)")
ax.set_title(FS("Reads assigned to their own barcode", "Reads assigned to\ntheir own barcode"), loc="left"); LETTER(ax, L)
# C abundance estimates
ax, L = panel("prop"); rows = []; rows_ip = []
for model in ("WDX4", "WDX10"):
    D = mc.Data(cubes, model)
    for ri, fc in enumerate(D.runs):
        R = D.rates(model, fc, "own run"); true = 100 * D.nS[fc] / D.nS[fc].sum()
        for how in ("first-order", "matrix", "calls"):
            pi = D.abundance(fc, R[:, :, 0], how); est = 100 * pi / pi.sum()
            for b in range(4): rows.append(dict(model=model, fc=fc, method=how, panel_index=b, sample=mm.SPECIES_AT[fc][b], estimated_share=est[b], true_share=true[b], ratio=pi[b] / D.nS[fc][b]))
        # C on the in-panel basis, as explainer Y (rates per in-panel IVT call; true = composition of the species reads
        # called to a loaded barcode), runs not distinguished
        KI = D.I[fc].sum(2); KS = D.S[fc].sum(2); rI = KI / KI.sum(1)[:, None]
        n_ip = np.linalg.solve(rI.T, D.species_calls(fc).sum(1)); est_ip = 100 * n_ip / n_ip.sum(); true_ip = 100 * KS.sum(1) / KS.sum()
        for b in range(4): rows_ip.append(dict(model=model, fc=fc, sample=mm.SPECIES_AT[fc][b], estimated_inpanel_share=est_ip[b], true_inpanel_share=true_ip[b]))
        ax.scatter(true_ip, est_ip, marker="o", s=36, color=mm.TOOL_COL[model], edgecolor="white", linewidth=0.4, zorder=3)
ab = pd.DataFrame(rows); save_table(ab, "S8_TS4_abundance_estimates"); save_table(pd.DataFrame(rows_ip), "S8_C_inpanel_proportions")
ax.plot([10, 46], [10, 46], color=mm.REF_GREY, ls=":", lw=1.2); ax.set_xlim(10, 46); ax.set_ylim(10, 46); ax.set_xlabel("True share of the species reads\ncalled to a loaded barcode (%)"); ax.set_ylabel(FS("Share estimated from the calls (%)", "Share estimated\nfrom the calls (%)"))
(None if NEW17 else ax.set_title(FS("Estimated and true sample proportions", "Estimated and true\nsample proportions"), loc="left")); LETTER(ax, L)
# D (old I) source of the sample proportions; the truth bar on the in-panel basis
ax, L = panel("source"); rows = []
for how, label in (("matrix", "simultaneous\nequations (as used)"), ("first-order", "assigned reads ÷\nIVT rate"), ("calls", "assigned\nreads alone")):
    dev = []
    for model in ("WDX4", "WDX10"):
        D = mc.Data(cubes, model)
        for fc in D.runs:
            P, Gd = mc.predict(D, fc, "abundance-corrected", "own run", abundance=how)
            for T in (99.0, 99.5): dev += list(np.array(mc.evaluate(D, fc, mc.select(P, Gd, T))["precision"]) - T)
    dev = np.array(dev); rows.append(dict(abundance_from=how, label=label, mean_abs_dev=np.mean(np.abs(dev)), short_gt_0p25=int((dev < -0.25).sum()), n=len(dev)))
ab2 = pd.DataFrame(rows)
# the true proportions of the species reads that received an in-panel call, in the units of the module's rates (per all IVT reads): n = in-panel
# called reads / the IVT's in-panel fraction, so that n x rate = called reads x rate per in-panel call (the old bar used all species reads)
dev = []
for model in ("WDX4", "WDX10"):
    D = mc.Data(cubes, model)
    for fc in D.runs:
        R = D.rates(model, fc, "own run"); KS = D.S[fc].sum(2); KI = D.I[fc].sum(2); pi = KS.sum(1) / (KI.sum(1) / D.nI[fc])
        e = pi[:, None, None] * R; tot = e.sum(0); P = 100 * np.stack([e[b, b] for b in range(4)]) / np.where(tot > 0, tot, np.nan)
        for T in (99.0, 99.5): dev += list(np.array(mc.evaluate(D, fc, mc.select(P, mm.suf(D.species_calls(fc)), T))["precision"]) - T)
dev = np.array(dev); ab2 = pd.concat([ab2, pd.DataFrame([dict(abundance_from="true", label="true\nproportions", mean_abs_dev=np.mean(np.abs(dev)), short_gt_0p25=int((dev < -0.25).sum()), n=len(dev))])])
# all samples assumed equal, and IVT proportions
for how in ("equal", "ivt"):
    dev = []
    for model in ("WDX4", "WDX10"):
        D = mc.Data(cubes, model)
        for fc in D.runs:
            R = D.rates(model, fc, "own run"); pi = np.ones(4) if how == "equal" else D.nI[fc]
            e = pi[:, None, None] * R; tot = e.sum(0); P = 100 * np.stack([e[b, b] for b in range(4)]) / np.where(tot > 0, tot, np.nan)
            for T in (99.0, 99.5): dev += list(np.array(mc.evaluate(D, fc, mc.select(P, mm.suf(D.species_calls(fc)), T))["precision"]) - T)
    dev = np.array(dev); ab2 = pd.concat([ab2, pd.DataFrame([dict(abundance_from=how, label="all samples\nequal" if how == "equal" else "proportions of\nthe IVT reads", mean_abs_dev=np.mean(np.abs(dev)), short_gt_0p25=int((dev < -0.25).sum()), n=len(dev))])])
save_table(ab2.drop(columns="label"), "S8_TS5_abundance_source")
pb = ab2[ab2.abundance_from != "first-order"]   # "assigned reads ÷ IVT rate" left out of the plot (kept in the table), one dark grey, larger labels
if NEW:   # horizontal bars, so that the two-line labels read across (at an angle, at 12 pt, they collided); same order, top to bottom
    ax.barh(range(len(pb)), pb.mean_abs_dev, color="0.3", height=0.62); ax.set_yticks(range(len(pb))); ax.set_yticklabels(pb.label); ax.invert_yaxis(); ax.grid(axis="y", visible=False)
    ax.set_xlabel("Mean absolute error\nfrom target (points)"); ax.set_title("Source of the\nsample proportions", loc="left"); LETTER(ax, L)
else:
    ax.bar(range(len(pb)), pb.mean_abs_dev, color="0.3", width=0.62); ax.set_xticks(range(len(pb))); ax.set_xticklabels(pb.label, fontsize=8, rotation=35, ha="right", rotation_mode="anchor"); ax.grid(axis="x", visible=False)
    ax.set_ylabel("Mean absolute error from target (points)"); ax.set_title("Source of the sample proportions", loc="left"); LETTER(ax, L)
# E (old D) predicted vs achieved at the chosen cutoffs
ax, L = panel("chosen"); w = per[per.model.isin(["WDX4", "WDX10"]) & (per.source == "own run")]
for rule, mk, mf in (("read-off", "o", "white"), ("abundance-corrected", "D", "black")):
    x = w[w.rule == rule]; ax.scatter(x.predicted - x.target, x.achieved - x.target, marker=mk, s=24, facecolor=mf, edgecolor="0.2", linewidth=0.6, label="IVT read-off" if rule == "read-off" else "IVT normalisation", zorder=3)
# dashed diagonal where achieved equals predicted, solid line where achieved equals the target; x from -0.35 so the five
# samples predicted to fall short of the target are in frame (they were cut off at -0.05)
ax.axhline(0, color="0.2", ls="-", lw=1.5, zorder=2); ax.plot([-0.35, 0.75], [-0.35, 0.75], color="0.45", ls="--", lw=1.1, zorder=2)
ax.set_xlabel("Predicted minus target (points)"); ax.set_ylabel("Achieved minus target (points)"); ax.set_xlim(-0.35, 0.75); ax.set_ylim(FS(-2.6, -4.4), 1.0)   # new: room below the points for the key
ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc="white", mec="0.2", mew=0.6, ms=5.5, label="IVT read-off"), Line2D([], [], marker="D", ls="", mfc="black", mec="0.2", ms=5, label="IVT normalisation"),
                   Line2D([], [], color="0.45", ls="--", lw=1.1, label="achieved = predicted")] + ([] if (NEW and not PRE25) else [Line2D([], [], color="0.2", lw=1.5, label="achieved = target")]), fontsize=FS(7.5, 12), loc="lower right"); (None if NEW17 else ax.set_title(FS("Predicted and achieved precision", "Predicted and\nachieved precision"), loc="left")); LETTER(ax, L)   # "achieved = target" out of the key (the y axis's 0), the three left drop clear of the points
import matplotlib.colors as mcolors
def line_col(sp, rule, model):
    if KL == "model": return mm.TOOL_COL[model]
    c = np.array(mcolors.to_rgb(mm.SPECIES_COL[sp])); return tuple(c * 0.8) if (sp == "mouse" and mm.SPECIES_OLD) else tuple(c)
for k_, model in enumerate(("WDX4", "WDX10")):
    ax, L = panel(model); D = mc.Data(cubes, model)
    for rule, ls_, lw_ in (("read-off", (0, (3.5, 2)), 1.1), ("abundance-corrected", "-", 1.3)):
        for fc in mm.RUNS[model]:
            cv = mc.curves(D, fc, rule, "own run"); SI = mm.suf(D.I[fc])
            for b in range(4):
                leaked = SI[:, b, :].sum(0) - SI[b, b, :]; ok = cv[b]["ok"] & (leaked[:len(cv[b]["ok"])] >= 10); sp = mm.SPECIES_COMMON[mm.SPECIES_AT[fc][b]]
                ax.plot(cv[b]["achieved"][ok], cv[b]["predicted"][ok], color=line_col(sp, rule, model), ls=ls_, lw=lw_, alpha=0.9, zorder=3 if rule == "abundance-corrected" else 2)
    ax.plot([96, 100], [96, 100], color=mm.REF_GREY, ls=":", lw=1.2, zorder=1); ax.set_xlim(96, 100.05); ax.set_ylim(96, 100.05)
    ax.set_xlabel("Achieved precision (%)"); ax.set_ylabel("Predicted precision (%)"); (ax.set_title(model) if NEW17 else ax.set_title(f"{model}, every cutoff", loc="left")); LETTER(ax, L)
    if k_ == 1:
        h = [Line2D([], [], color="0.3", ls=(0, (3.5, 2)), lw=1.1, label="IVT read-off"), Line2D([], [], color="0.3", lw=1.3, label="IVT normalisation")]   # colour = model, as the panel titles say
        if KL == "species": h += [Line2D([], [], color=line_col(sp, "x", model), lw=2, label=sp.capitalize()) for sp in ("Arabidopsis", "human", "mouse", "yeast")]
        ax.legend(handles=h, fontsize=FS(7, 12), loc="lower right", ncol=1, **({"bbox_to_anchor": (1.035, 0)} if (NEW and not PRE25) else {}))   # a little to the right, off the diagonal
# H (old E) run-level precision, IVT reads of the same or the other run
ax, L = panel("run"); xs = {99.0: 0, 99.5: 1, 99.9: 2}; SIMPLE_I = NEW and not PRE25   # I's symbols simplified (one marker for both runs; the target as grey bars, in the key)
for model in ("WDX4", "WDX10"):
    for ri, fc in enumerate(mm.RUNS[model]):
        for src, ls_, mf in (("own run", "-", mm.TOOL_COL[model]), ("other run", ":", "white")):
            g = per[(per.model == model) & (per.fc == fc) & (per.rule == "abundance-corrected") & (per.source == src)].drop_duplicates("target").sort_values("target")
            ax.plot([xs[t] for t in g.target], g.run_precision, color=mm.TOOL_COL[model], ls=ls_, lw=1.3, marker=("o" if SIMPLE_I else mm.RUN_MARK[ri]), mfc=mf, mec=mm.TOOL_COL[model], markersize=5.5)
(ax.plot([0, 1, 2], [99, 99.5, 99.9], color=mm.REF_GREY, ls="none", marker="_", markersize=16, mew=2, zorder=5) if SIMPLE_I else ax.plot([0, 1, 2], [99, 99.5, 99.9], color=mm.REF_GREY, ls=":", lw=1.4, marker="_", markersize=14)); ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["99", "99.5", "99.9"]); ax.set_xlim(-0.3, 2.3)
if NEW: ax.set_ylim(98.25, 99.97)   # room below the lines for the key
ax.set_xlabel("Precision target (%)"); ax.set_ylabel("Species precision, run (%)"); ax.grid(axis="x", visible=False)
legI = ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL["WDX4"], lw=2, label="WDX4"), Line2D([], [], color=mm.TOOL_COL["WDX10"], lw=2, label="WDX10"), Line2D([], [], color="0.3", lw=1.3, marker="o", label="IVT reads, same run"),
                   Line2D([], [], color="0.3", lw=1.3, ls=":", marker="o", mfc="white", label="IVT reads, other run")] + ([Line2D([], [], color=mm.REF_GREY, ls="none", marker="_", markersize=16, mew=2, label="target")] if SIMPLE_I else []), fontsize=FS(7, 12), loc="lower right")
if SIMPLE_I:   # the key, a row longer, kept 0.1 points clear of the lowest point's centre (its marker reaches 0.03 below): the y axis extended down as far as that needs (the key's top is a fixed share of the axes)
    low = min(per[per.model.isin(["WDX4", "WDX10"]) & (per.rule == "abundance-corrected") & per.source.isin(["own run", "other run"])].run_precision); y1 = ax.get_ylim()[1]
    fig.canvas.draw(); h = (legI.get_window_extent(fig.canvas.get_renderer()).y1 - ax.bbox.y0) / ax.bbox.height; y0 = min(ax.get_ylim()[0], (low - 0.1 - h * y1) / (1 - h)); ax.set_ylim(y0, y1)
    print(f"I: y axis from {y0:.3f} (the key's top at {y0 + h * (y1 - y0):.3f}, the lowest point {low:.3f})")
ax.set_title("Precision of the run", loc="left"); LETTER(ax, L)
if G3:                                                                          # the mock: PNG only, beside the current figure
    if NEW: ALIGN_LETTERS(fig)
    if NEW and not PRE25 and not G6:   # E's bars and labels centred between D's plot and F's y label; E's letter and title kept in the column
        fig.canvas.draw(); r_ = fig.canvas.get_renderer(); aD, aE, aF = AXES["prop"], AXES["source"], AXES["chosen"]
        def shown(a_, labels, along):   # the tick labels drawn (get_ticklabels also returns those of ticks beyond the limits, e.g. D's 50)
            bb = a_.bbox; out = []
            for t in labels:
                if not t.get_text(): continue
                e = t.get_window_extent(r_); c = (e.x0 + e.x1) / 2 if along == "x" else (e.y0 + e.y1) / 2
                if (bb.x0 - 1 <= c <= bb.x1 + 1) if along == "x" else (bb.y0 - 1 <= c <= bb.y1 + 1): out.append(e)
            return out
        def gaps():
            fig.canvas.draw(); dright = max([aD.bbox.x1] + [e.x1 for e in shown(aD, aD.get_xticklabels(), "x")])
            eleft = min(e.x0 for e in shown(aE, aE.get_yticklabels(), "y")); eright = max([aE.bbox.x1] + [e.x1 for e in shown(aE, aE.get_xticklabels(), "x")])
            return eleft - dright, aF.yaxis.label.get_window_extent(r_).x0 - eright   # D's plot to E's labels, E's bars to F's y label (pixels)
        g0 = gaps(); dx = (g0[1] - g0[0]) / 2; pos = aE.get_position(); dfx = dx / fig.bbox.width; sf = dfx / pos.width
        aE.set_position([pos.x0 + dfx, pos.y0, pos.width, pos.height]); aE._left_title.set_x(-sf)
        for a_, t_ in LETTERS:
            if a_ is aE: t_.set_x(-0.3 - sf)
        g1 = gaps(); print(f"E moved right {dx / fig.dpi:.2f} in: gaps D to E and E to F were {g0[0] / fig.dpi:.2f} and {g0[1] / fig.dpi:.2f} in, now {g1[0] / fig.dpi:.2f} and {g1[1] / fig.dpi:.2f}")
    OUTP = os.environ.get("S8_OUT", os.path.join(mm.OUT, "FigS08_calibration_checks" + ("_pre21nov" if PRE21 else "_pre25nov" if PRE25 else ("" if NEW17 else "_pre17dec") if G6 else "_pre27nov") + ".png"))
    fig.savefig(OUTP, dpi=300, bbox_inches="tight"); fig.savefig(OUTP[:-4] + ".pdf", bbox_inches="tight"); print("wrote", os.path.basename(OUTP))
    if G6: print("2 x 3: the panels C, E and I of the 3 x 3 computed and checked, not drawn")
else:
    OUTP = os.environ.get("S8_OUT", os.path.join(mm.OUT, "S8_calibration_checks_80pct.png") if KL == "model" else os.path.join(mm.OUT, "S8_calibration_checks_80pct_FG_species_colours.png"))
    fig.savefig(OUTP, dpi=300, bbox_inches="tight"); fig.savefig(OUTP[:-4] + ".pdf", bbox_inches="tight"); print("wrote", os.path.basename(OUTP))
print(ab2[["abundance_from", "mean_abs_dev", "short_gt_0p25", "n"]].round(3).to_string(index=False))
