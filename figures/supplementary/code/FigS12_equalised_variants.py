"""Supplementary Figure 12, "Variants of the rare-sample test of Figure 6"."""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..", ".."); sys.path.insert(0, HERE)
import mm_common as mm; __import__("os").makedirs(mm.OUT, exist_ok=True)
plt = mm.style()
PRE25 = os.environ.get("S12_PRE25NOV") == "1"; FIX25 = not PRE25
PRE21 = os.environ.get("S12_PRE21NOV") == "1"   # Arial, nothing under 7 pt and titles at least 8 pt printed; S12_PRE21NOV=1 redraws the finalised figure byte for byte (to *_pre21nov)
PRE9DEC = os.environ.get("S12_PRE9DEC") == "1" or PRE25 or PRE21
NEW17 = (not PRE9DEC) and os.environ.get("S12_PRE17DEC") != "1"   # the titles of B, C and D removed, the model names of A centred (header)
if not PRE21: plt.rcParams.update({"font.family": "Arial", "font.size": 12, "axes.titlesize": 14, "axes.labelsize": 13, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12})
FS = (lambda old, new: old) if PRE21 else (lambda old, new: new)
LETTERS = []
def LETTER(ax, letter, dx=-0.2, dy=1.06):
    if PRE21: return mm.panel_letter(ax, letter, dx=dx, dy=dy)
    t_ = ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left"); LETTERS.append((ax, t_))
def ALIGN_LETTERS(fig):   # each row's letters level with the top of the row's highest title
    fig.canvas.draw(); r = fig.canvas.get_renderer(); rows_ = {}
    for ax, t_ in LETTERS: rows_.setdefault(round(ax.get_position().y1, 3), []).append((ax, t_))
    for items in rows_.values():
        _tops = [tt.get_window_extent(r).y1 for ax, _ in items for tt in (ax.title, ax._left_title, ax._right_title) if tt.get_text()]
        if not _tops: continue   # a row with no titles: its letters stay where LETTER put them
        top = max(_tops)
        for ax, t_ in items: t_.set_va("top"); t_.set_y(ax.transAxes.inverted().transform((0, top))[1])
from matplotlib.lines import Line2D
t = pd.read_csv(os.path.join(mm.TAB, "T80_composition_shift_equalised.tsv"), sep="\t"); ti = pd.read_csv(os.path.join(mm.ROOT, "data", "supplementary", "T80_composition_shift_equalised_ivt_thinned.tsv"), sep="\t")
FACT = [25.0, 10.0, 5.0, 2.0, 1.0, 0.5]; XT = [25, 10, 5, 2, 1, 0.5]; T = 99.0
SD = os.environ.get("S12_POINTS") != "1"   # mean +- 1 SD over the eight cases, no case points (the default)
NSER = {"A": 6, "B": 4, "C": 4, "D": 2, "A_SeqTagger": 2, "A_WDX4": 2, "A_WDX10": 2}; SEEN = {}                            # series per panel, nudged apart on the log axis
def axis(ax):
    ax.set_xscale("log"); ax.set_xticks(XT); ax.set_xticklabels([f"{x:g}" for x in XT]); ax.minorticks_off(); ax.invert_xaxis(); ax.set_xlim(34, 0.36); ax.set_xlabel(FS("Share of the sample in the library (%)", "Share of the sample\nin the library (%)"))
def series(tab, model, rule, col):
    r = tab[(tab.scope == "rare sample") & (tab.model == model) & (tab.rule == rule) & ((tab.target == T) if rule != "published" else True) & tab.factor.isin(FACT)]
    cases = r.groupby(["fc", "rare_sample", "factor"]).agg(share=("share_of_library", "mean"), v=(col, "mean")).reset_index()
    m = cases.groupby("factor").agg(share=("share", "mean"), v=("v", "mean"), n=("v", "size")).reindex(FACT); return m, cases
STY = {"published": dict(mfc=None, ls="-", marker="o"), "ivt": dict(mfc="white", ls="--", marker="o"), "ivt_thin": dict(mfc="white", ls="--", marker="s"), "readoff": dict(mfc=None, ls="--", marker="D")}   # two line styles only
STY9 = {"published": dict(mfc=None, ls="-", marker="o", ms=7.6, cap=4.2, z=3), "ivt_thin": dict(mfc=None, ls="-", marker="s", ms=8.2, cap=4.2, z=3), "readoff": dict(mfc=None, ls="-", marker="D", ms=7.4, cap=4.2, z=3),
        "ivt": dict(mfc="white", ls="--", marker="o", ms=5.0, cap=2.4, z=5)}   # the comparison series larger and underneath, IVT normalisation smaller and on top, so a coinciding pair shows as an open circle inside a filled marker
if not PRE9DEC: STY = STY9
def H9(key, label, color="0.3"):   # key handle drawn as its series is
    s = STY9[key]; return Line2D([], [], color=color, marker=s["marker"], ms=s["ms"], mew=1.3, mfc=(color if s["mfc"] is None else "white"), mec=color, lw=1.6, ls=s["ls"], label=label)
SW9 = lambda m_: Line2D([], [], color=mm.TOOL_COL[m_], lw=5, solid_capstyle="butt", label=m_)   # model colour as a swatch (a thin solid line would read as a series)
def plot(ax, tab, model, rule, col, key, rows, label):
    m, cases = series(tab, model, rule, col); c = mm.TOOL_COL[model]; s = STY[key]; fc_ = c if s["mfc"] is None else s["mfc"]
    if SD:                                                                       # mean +- 1 SD of the eight cases, series nudged apart
        k = SEEN.get(label, 0); SEEN[label] = k + 1; n = NSER[label]; w = {"B": 0.17}.get(label, {6: 0.10, 4: 0.075, 2: 0.05}[n])
        x = m.share * (np.exp(np.linspace(-w, w, n)[k]) if PRE9DEC else 1.0); sd = cases.groupby("factor").v.std(ddof=1).reindex(FACT); m = m.assign(sd=sd)
        if PRE9DEC:
            ax.errorbar(x, m.v, yerr=sd, fmt="none", ecolor=c, elinewidth=1.2, capsize=3, capthick=1.2, zorder=3)
            ax.plot(x, m.v, color=c, lw=1.6, ls=s["ls"], marker=s["marker"], ms=6.5, mew=1.4, mfc=fc_, mec=c, zorder=4)
        else:   # every series at its own share, the stacking set by zorder
            ax.errorbar(x, m.v, yerr=sd, fmt="none", ecolor=c, elinewidth=1.1, capsize=s["cap"], capthick=1.1, zorder=s["z"])
            ax.plot(x, m.v, color=c, lw=1.6, ls=s["ls"], marker=s["marker"], ms=s["ms"], mew=1.3, mfc=fc_, mec=c, zorder=s["z"] + 1)
    else:
        ax.scatter(cases.share, cases.v, s=14, marker=s["marker"], facecolor=fc_, edgecolor=c, linewidth=0.8, alpha=0.5, zorder=2)
        ax.plot(m.share, m.v, color=c, lw=1.6, ls=s["ls"], marker=s["marker"], ms=6.5, mew=1.4, mfc=fc_, mec=c, zorder=4)
    for f_, row in m.iterrows(): rows.append(dict(panel=label, model=model, series=key, share_pct=f_, mean=row.v, sd=row.get("sd", np.nan), cases=int(row.n)))
if SD:
    _AX = 10.0 * (0.94 - 0.1) / 2.62; _GAP = 1.5; _TOP = 0.6; _BOT = 1.0; _H = 2 * _AX + _GAP + _TOP + _BOT
    fig = plt.figure(figsize=((11.2, _H) if NEW17 else FS((13.2, 9.0), (11.2, 10.0)))); gs = fig.add_gridspec(2, 3, hspace=(_GAP / _AX if NEW17 else FS(0.42, 0.62)), wspace=FS(0.3, 0.5), left=FS(0.06, 0.08), right=0.99, top=(1 - _TOP / _H if NEW17 else 0.94), bottom=(_BOT / _H if NEW17 else FS(0.08, 0.1))); rows = []
    axB, axC, axD = (fig.add_subplot(gs[1, k]) for k in range(3))
    for k_, model in enumerate(("SeqTagger", "WDX4", "WDX10")):
        ax = fig.add_subplot(gs[0, k_]); lab = f"A_{model}"
        plot(ax, t, model, "shipped thresholds", "retention", "published", rows, lab); plot(ax, t, model, "abundance-corrected", "retention", "ivt", rows, lab)
        axis(ax); ax.set_ylim(0, 100); ax.set_title(model, loc=("center" if NEW17 else "left"), **({"pad": 12} if (FIX25 and not PRE21) else {}))   # the one-line titles of A a little higher, so its letter clears the 100 label
        if k_ == 0:
            ax.set_ylabel(FS("Retention of the thinned sample (%)", "Retention of the\nthinned sample (%)")); LETTER(ax, "A")
            if PRE9DEC: ax.legend(handles=[Line2D([], [], color="0.3", marker="o", ms=6.5, lw=1.6, label="published settings"), Line2D([], [], color="0.3", marker="o", mfc="white", ms=6.5, lw=1.6, ls="--", label=FS("IVT normalisation, 99% target", "IVT normalisation,\n99% target"))], fontsize=FS(7.5, 12), loc="lower left", **(dict(handlelength=2.2, borderaxespad=0.1, labelspacing=0.3, bbox_to_anchor=(0, -0.02)) if (FIX25 and not PRE21) else dict(handlelength=3.2)))   # lower and tighter, clear of the 1% error bar
            else: ax.legend(handles=[H9("published", "published settings"), H9("ivt", "IVT normalisation,\n99% target")], fontsize=12, loc="lower left", handlelength=2.6, borderaxespad=0.1, labelspacing=0.3, bbox_to_anchor=(0, -0.02))
    # B IVT reads thinned with their sample
    ax = axB
    for model in ("WDX4", "WDX10"):
        plot(ax, t, model, "abundance-corrected", "achieved", "ivt", rows, "B"); plot(ax, ti, model, "abundance-corrected", "achieved", "ivt_thin", rows, "B")
    axis(ax); ax.set_ylim(85, 100.3); ax.set_ylabel(FS("Precision of the thinned sample (%)", "Precision of the\nthinned sample (%)")); (None if NEW17 else ax.set_title(FS("IVT reads thinned with their sample", "IVT reads thinned\nwith their sample"), loc="left")); LETTER(ax, "B")
    if PRE9DEC: ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2, label=m) for m in ("WDX4", "WDX10")] + [Line2D([], [], color="0.3", marker="o", mfc="white", ms=6.5, lw=1.6, ls="--", label=FS("IVT reads not thinned (Figure 6)", "IVT reads not thinned\n(Figure 6)")), Line2D([], [], color="0.3", marker="s", mfc="white", ms=6.5, lw=1.6, ls="--", label=FS("IVT reads thinned with the sample", "IVT reads thinned\nwith the sample"))], fontsize=FS(7, 12), loc="lower left", handlelength=3.2)
    else: ax.legend(handles=[SW9(m) for m in ("WDX4", "WDX10")] + [H9("ivt", "IVT reads not thinned\n(Figure 6)"), H9("ivt_thin", "IVT reads thinned\nwith the sample")], fontsize=12, loc="lower left", handlelength=3.2)
    # C IVT read-off against IVT normalisation
    ax = axC
    for model in ("WDX4", "WDX10"):
        plot(ax, t, model, "read-off", "achieved", "readoff", rows, "C"); plot(ax, t, model, "abundance-corrected", "achieved", "ivt", rows, "C")
    axis(ax); ax.set_ylim(40, 100.5); ax.set_ylabel(FS("Precision of the thinned sample (%)", "Precision of the\nthinned sample (%)")); (None if NEW17 else ax.set_title(FS("IVT read-off against IVT normalisation, 99% target", "IVT read-off against IVT\nnormalisation, 99% target"), loc="left")); LETTER(ax, "C")
    if PRE9DEC: ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2, label=m) for m in ("WDX4", "WDX10")] + [Line2D([], [], color="0.3", marker="D", ms=6.5, lw=1.6, ls="--", label="IVT read-off"), Line2D([], [], color="0.3", marker="o", mfc="white", ms=6.5, lw=1.6, ls="--", label="IVT normalisation")], fontsize=FS(7, 12), loc="lower left", handlelength=3.2)
    else: ax.legend(handles=[SW9(m) for m in ("WDX4", "WDX10")] + [H9("readoff", "IVT read-off"), H9("ivt", "IVT normalisation")], fontsize=12, loc="lower left", handlelength=3.2)
    # D SeqTagger
    ax = axD
    plot(ax, t, "SeqTagger", "shipped thresholds", "achieved", "published", rows, "D"); plot(ax, t, "SeqTagger", "abundance-corrected", "achieved", "ivt", rows, "D")
    axis(ax); ax.set_ylim(85, 100.3); ax.set_ylabel(FS("Precision of the thinned sample (%)", "Precision of the\nthinned sample (%)")); (None if NEW17 else ax.set_title(FS("SeqTagger: published setting against IVT normalisation", "SeqTagger: published setting\nagainst IVT normalisation"), loc="left")); LETTER(ax, "D")
    if PRE9DEC: ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL["SeqTagger"], marker="o", ms=6.5, lw=1.6, label="baseQ ≥ 50 (published)"), Line2D([], [], color=mm.TOOL_COL["SeqTagger"], marker="o", mfc="white", ms=6.5, lw=1.6, ls="--", label=FS("IVT normalisation on baseQ, 99% target", "IVT normalisation on\nbaseQ, 99% target"))], fontsize=FS(7, 12), loc="lower left", handlelength=3.2)
    else: ax.legend(handles=[H9("published", "baseQ ≥ 50 (published)", mm.TOOL_COL["SeqTagger"]), H9("ivt", "IVT normalisation on\nbaseQ, 99% target", mm.TOOL_COL["SeqTagger"])], fontsize=12, loc="lower left", handlelength=3.2)
    if not PRE21: ALIGN_LETTERS(fig)
    OUT13 = os.path.join(mm.OUT, "FigS12_equalised_variants" + ("_pre21nov" if PRE21 else "_pre25nov" if PRE25 else "_pre9dec" if PRE9DEC else "" if NEW17 else "_pre17dec"))
    fig.savefig(OUT13 + ".png", dpi=FS(250, 300), bbox_inches="tight"); fig.savefig(OUT13 + ".pdf", bbox_inches="tight")
    pd.DataFrame(rows).to_csv(os.path.join(mm.OUT, "S12_table_means.tsv"), sep="\t", index=False, float_format="%.3f"); print("wrote FigS12_equalised_variants and S12_table_means.tsv"); raise SystemExit
fig, axes = plt.subplots(2, 2, figsize=(11.6, 9.2)); fig.subplots_adjust(left=0.075, right=0.985, top=0.95, bottom=0.075, hspace=0.38, wspace=0.26); rows = []
# A retention, three models
ax = axes[0, 0]
for model in mm.MODELS:
    plot(ax, t, model, "shipped thresholds", "retention", "published", rows, "A"); plot(ax, t, model, "abundance-corrected", "retention", "ivt", rows, "A")
axis(ax); ax.set_ylim(0, 100); ax.set_ylabel("Retention of the thinned sample (%)"); ax.set_title("Retention at a 99% target", loc="left"); mm.panel_letter(ax, "A", dx=-0.14)
ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2, label=m) for m in mm.MODELS] + [Line2D([], [], color="0.3", marker="o", ms=6.5, lw=1.6, label="published settings"), Line2D([], [], color="0.3", marker="o", mfc="white", ms=6.5, lw=1.6, ls="--", label="IVT normalisation, 99% target")], fontsize=7, loc="lower left", ncol=2)
# B IVT reads thinned with their sample
ax = axes[0, 1]
for model in ("WDX4", "WDX10"):
    plot(ax, t, model, "abundance-corrected", "achieved", "ivt", rows, "B"); plot(ax, ti, model, "abundance-corrected", "achieved", "ivt_thin", rows, "B")
axis(ax); ax.set_ylim(85, 100.3); ax.set_ylabel("Precision of the thinned sample (%)"); ax.set_title("IVT reads thinned with their sample", loc="left"); mm.panel_letter(ax, "B", dx=-0.14)
ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2, label=m) for m in ("WDX4", "WDX10")] + [Line2D([], [], color="0.3", marker="o", mfc="white", ms=6.5, lw=1.6, ls="--", label="IVT reads not thinned (Figure 6)"), Line2D([], [], color="0.3", marker="s", mfc="white", ms=6.5, lw=1.6, ls="--", label="IVT reads thinned with the sample")], fontsize=7, loc="lower left", handlelength=3.2)
# C IVT read-off against IVT normalisation
ax = axes[1, 0]
for model in ("WDX4", "WDX10"):
    plot(ax, t, model, "read-off", "achieved", "readoff", rows, "C"); plot(ax, t, model, "abundance-corrected", "achieved", "ivt", rows, "C")
axis(ax); ax.set_ylim(40, 100.5); ax.set_ylabel("Precision of the thinned sample (%)"); ax.set_title("IVT read-off against IVT normalisation, 99% target", loc="left"); mm.panel_letter(ax, "C", dx=-0.14)
ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2, label=m) for m in ("WDX4", "WDX10")] + [Line2D([], [], color="0.3", marker="D", ms=6.5, lw=1.6, ls="--", label="IVT read-off"), Line2D([], [], color="0.3", marker="o", mfc="white", ms=6.5, lw=1.6, ls="--", label="IVT normalisation")], fontsize=7, loc="lower left", handlelength=3.2)
# D SeqTagger
ax = axes[1, 1]
plot(ax, t, "SeqTagger", "shipped thresholds", "achieved", "published", rows, "D"); plot(ax, t, "SeqTagger", "abundance-corrected", "achieved", "ivt", rows, "D")
axis(ax); ax.set_ylim(85, 100.3); ax.set_ylabel("Precision of the thinned sample (%)"); ax.set_title("SeqTagger: published setting against IVT normalisation", loc="left"); mm.panel_letter(ax, "D", dx=-0.14)
ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL["SeqTagger"], marker="o", ms=6.5, lw=1.6, label="baseQ ≥ 50 (published)"), Line2D([], [], color=mm.TOOL_COL["SeqTagger"], marker="o", mfc="white", ms=6.5, lw=1.6, ls="--", label="IVT normalisation on baseQ, 99% target")], fontsize=7, loc="lower left", handlelength=3.2)
fig.savefig(os.path.join(mm.OUT, "FigS12_equalised_variants_points.png"), dpi=250, bbox_inches="tight")   # the previous layout, for checks only
S = pd.DataFrame(rows)
pd.set_option("display.width", 220); print(S.pivot_table(index=["panel", "model", "series"], columns="share_pct", values="mean").round(1)[FACT[::-1][::-1]].to_string()); print("cases per point:", sorted(S.cases.unique()))
