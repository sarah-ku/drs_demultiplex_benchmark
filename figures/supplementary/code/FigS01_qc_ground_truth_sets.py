"""Supplementary Figure 1, "Quality control and read mapping"."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.stats import gaussian_kde
import mm_common as mm; __import__("os").makedirs(mm.OUT, exist_ok=True)
plt = mm.style()
from matplotlib.lines import Line2D
HERE = os.path.dirname(os.path.abspath(__file__)); OUTD = mm.OUT
NO3P = os.environ.get("S1_NO3P") == "1"
SWEEP = NO3P and os.environ.get("S1_PRESWEEP") != "1"
SWAP = SWEEP and os.environ.get("S1_PRE22NOV") != "1"   # rows 3 and 4 swapped (header)
PCT = SWAP and os.environ.get("S1_PREPCT") != "1"   # A and B as % of reads (header)
NEW17 = PCT and os.environ.get("S1_PRE17DEC") != "1"   # plot titles removed (header)
NEW19 = NEW17 and os.environ.get("S1_PRE19DEC") != "1"   # A to D only (header)
R_SET, R_REQ = (3, 2) if SWAP else (2, 3)                # grid rows of the read-set panels (were E, F) and of the requirement sweep (were G, H)
if SWEEP: plt.rcParams.update({"font.size": 12, "axes.titlesize": 13.5, "axes.labelsize": 13, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "font.family": "Arial"})
F = (lambda old, new: new) if SWEEP else (lambda old, new: old)
LETTERS = []
def LETTER(ax, letter, dx=-0.13, dy=1.06):
    if SWEEP: t = ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left"); LETTERS.append((ax, t)); return t
    mm.panel_letter(ax, letter, dx=dx, dy=dy)
d = mm.load(["fc", "scope_primary", "exp_primary", "scope_seg3", "exp_seg3", "ref_aln80", "ref_mapq60", "ref_seg3", "mapq", "qs", "rlen", "alen", "st_call", "st_q", "w4_def", "w10_def"])
if NEW19:   # two rows, with the panel size and the margins (in inches) of the four-row figure
    _h = 12.35 * (0.97 - 0.055) / (4 + 3 * 0.45); _top, _bot = 12.35 * 0.03, 12.35 * 0.055; _H = 2 * _h + 0.45 * _h + _top + _bot
    fig = plt.figure(figsize=(11.2, _H)); gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.26, left=0.075, right=0.985, top=1 - _top / _H, bottom=_bot / _H)
else:
    fig = plt.figure(figsize=(11.2, (12.35 if NEW17 else F(12.6, 13.0)))); gs = fig.add_gridspec(4, 2, hspace=(0.45 if NEW17 else F(0.48, 0.55)), wspace=F(0.22, 0.26), left=0.075, right=0.985, top=0.97, bottom=0.055)
ax1 = fig.add_subplot(gs[0, 0]); ax2 = fig.add_subplot(gs[0, 1])
for fc in mm.FCS:
    x = d[d.fc == fc]; sub = x.sample(200_000, random_state=42)
    q = sub.qs.dropna().to_numpy(); g = np.linspace(0, 40, 400); ax1.plot(g, 100 * gaussian_kde(q)(g) if PCT else gaussian_kde(q)(g), color=mm.FC_COL[fc], lw=1.6, label=F(f"{fc}  ({len(x)/1e6:.2f} M reads)", f"{fc} ({len(x)/1e6:.2f} M)"))
    L = np.log10(sub.rlen[sub.rlen > 0].to_numpy()); g2 = np.linspace(1, 5, 500); ax2.plot(g2, 10 * gaussian_kde(L)(g2) if PCT else gaussian_kde(L)(g2), color=mm.FC_COL[fc], lw=1.6)
ax1.set_xlabel("Mean read quality score"); ax1.set_ylabel("Percentage of reads\nper quality score" if PCT else "Density"); (None if NEW17 else ax1.set_title("Read quality, all basecalled reads", loc="left")); ax1.legend(**(dict(fontsize=8) if not SWEEP else dict(fontsize=12, title="Basecalled reads", title_fontsize=12, alignment="left", loc="upper left", handlelength=1.2, handletextpad=0.5, borderaxespad=0.3))); LETTER(ax1, "A")   # sweep: the key in the empty upper left (at 12 pt it overlapped the peak on the right)
ax2.set_xticks([1, 2, 3, 4, 5]); ax2.set_xticklabels(["10", "100", "1,000", "10,000", "100,000"]); ax2.set_xlabel("Read length (nt)"); ax2.set_ylabel("Percentage of reads\nper read length" if PCT else "Density (per log10 nt)"); ax2.set_yticks([0, 5, 10]) if PCT else None; (None if NEW17 else ax2.set_title("Read length, all basecalled reads", loc="left")); LETTER(ax2, "B")
for k, scope in enumerate(("IVT", "species")):
    ax = fig.add_subplot(gs[1, k])
    for fc in mm.FCS:
        x = d[(d.fc == fc)]; n = len(x); mq = x.mapq[(x.scope_primary == scope)].to_numpy(); cnt = np.bincount(np.clip(mq, 0, 60), minlength=61); surv = mm.suf(cnt)
        ax.plot(range(61), 100 * surv / n, color=mm.FC_COL[fc], lw=1.6, label=fc)
    ax.set_xlabel("Minimum MAPQ"); ax.set_ylabel((f"Reads mapped to {'an IVT' if scope == 'IVT' else 'a species'}\n(% of all reads)") if NEW17 else F("Reads mapped (% of all reads)", "Reads mapped\n(% of all reads)")); (None if NEW17 else ax.set_title(f"Reads mapped to {'an IVT' if scope == 'IVT' else 'a species'}", loc="left")); ax.set_ylim(0, 2.5 if scope == "IVT" else 90)   # top tick above the data (maxima 2.32% and 85.93%); mm.panel_letter(ax, "CD"[k], dx=-0.13)
    if NO3P: LETTER(ax, "CD"[k])   # the call above sits in the comment
if NEW19:   # the figure ends here: the read-set and minimum-aligned-share panels are Supplementary Figure 2 (FigS02_removed_reads.py)
    out_png = os.environ.get("S1_OUT", os.path.join(mm.OUT, "FigS01_qc_ground_truth_sets.png")); fig.savefig(out_png, dpi=300, bbox_inches="tight"); fig.savefig(out_png[:-4] + ".pdf", bbox_inches="tight"); print("wrote", out_png); sys.exit(0)
# ---- the three sets at the published settings, each with its own labels
call = {"SeqTagger": np.where((d.st_call >= 0) & (d.st_q >= 50), d.st_call, -1), "WDX4": d.w4_def.to_numpy(), "WDX10": d.w10_def.to_numpy()}
scp, sca = d.scope_primary.astype(str).to_numpy(), d.scope_seg3.astype(str).to_numpy(); exp_p, exp_a = d.exp_primary.to_numpy(), d.exp_seg3.to_numpy(); fcv = d.fc.astype(str).to_numpy()
m60 = np.isin(scp, ["species", "IVT"]) & (d.mapq.to_numpy() >= 60); r80 = d.ref_aln80.to_numpy(); r6 = d.ref_seg3.to_numpy(); rows = []
for model in mm.MODELS:
    c = call[model]
    for fc in mm.RUNS[model]:
        for scope in ("species", "IVT"):
            fs = (fcv == fc); base = fs & (scp == scope) & m60
            for name, m, ex in (("Unique mapping only", base, exp_p), ("Unique mapping with 80% minimum mapping", base & r80, exp_p), ("removed by the 80% rule", base & ~r80, exp_p), ("Unique mapping for 3' most mapping segment", fs & (sca == scope) & r6, exp_a)):
                inp = (c[m] >= 0); cor = (c[m] == ex[m]); rows.append(dict(model=model, fc=fc, scope=scope, reference_set=name, reads=int(m.sum()), retention=100 * inp.mean(), precision=100 * cor.sum() / inp.sum()))
rs = pd.DataFrame(rows); rs.to_csv(os.environ.get("S1_TABLE", os.path.join(OUTD, "S1_table_reference_sets_80pct.tsv")), sep="\t", index=False)
ax = fig.add_subplot(gs[R_SET, 0]); rem = rs[(rs.reference_set == "removed by the 80% rule") & (rs.model != "WDX10")]; tot = rs[(rs.reference_set == "Unique mapping only") & (rs.model != "WDX10")]
for k, scope in enumerate(("IVT", "species")):
    for j, fc in enumerate(mm.FCS):
        a = rem[(rem.fc == fc) & (rem.scope == scope)].reads.iloc[0]; b = tot[(tot.fc == fc) & (tot.scope == scope)].reads.iloc[0]
        ax.bar(k * 5 + j, 100 * a / b, color=mm.FC_COL[fc], width=0.8)
        if not NO3P: ax.text(k * 5 + j, 100 * a / b + 0.08, f"{a:,}", ha="center", fontsize=6.5, rotation=90, va="bottom")
ax.set_xticks([1.5, 6.5]); ax.set_xticklabels(["IVT", "Species"]); ax.set_ylabel(F("MAPQ ≥ 60 reads removed (%)", "MAPQ ≥ 60 reads\nremoved (%)")); ax.set_ylim(0, 5 if NO3P else 6.2); ax.grid(axis="x", visible=False); (None if NEW17 else ax.set_title("Reads removed by the 80% rule", loc="left")); LETTER(ax, "G" if SWAP else "E")
ax = fig.add_subplot(gs[R_SET, 1]); k = 0; xt, xl = [], []
STY = {"Unique mapping only": dict(marker="o", facecolor="white", dx=-0.26), "Unique mapping with 80% minimum mapping": dict(marker="s", facecolor=None, dx=0.0), "Unique mapping for 3' most mapping segment": dict(marker="D", facecolor="white", dx=0.26)}   # the 80% set filled (the ground truth), the others hollow
if NO3P: STY.pop("Unique mapping for 3' most mapping segment"); STY["Unique mapping only"]["dx"] = -0.15; STY["Unique mapping with 80% minimum mapping"]["dx"] = 0.15
for model in mm.MODELS:
    for ri, fc in enumerate(mm.RUNS[model]):
        g = rs[(rs.model == model) & (rs.fc == fc) & (rs.scope == "species")].set_index("reference_set")
        for name, st in STY.items(): ax.scatter(k + st["dx"], g.loc[name, "precision"], marker=st["marker"], s=40, facecolor=(st["facecolor"] or mm.TOOL_COL[model]), edgecolor=mm.TOOL_COL[model], linewidth=1.2, zorder=3)
        ax.scatter(k + (0.15 if NO3P else 0.0), g.loc["removed by the 80% rule", "precision"], marker="x", s=36, color="0.35", zorder=3)
        xt.append(k); xl.append(f"{model}\n{fc}"); k += 1
ax.set_xticks(xt)
if not SWEEP: ax.set_xticklabels(xl, fontsize=7.5)
else:   # sweep: the flow cell under each column, each model named once under its pair (as S2)
    ax.set_xticklabels([l_.split("\n")[1] for l_ in xl])
    for model in mm.MODELS: ax.annotate(model, xy=(np.mean([x_ for x_, l_ in zip(xt, xl) if l_.split("\n")[0] == model]), 0), xycoords=("data", "axes fraction"), xytext=(0, -22), textcoords="offset points", ha="center", va="top", fontsize=12.5)
ax.set_ylabel(F("In-panel precision, species reads (%)", "In-panel precision,\nspecies reads (%)")); ax.grid(axis="x", visible=False)
LAB = (dict(gt="MAPQ ≥ 60, ≥ 80% aligned (ground truth)", all="MAPQ ≥ 60, any aligned share", rem="MAPQ ≥ 60, < 80% aligned (removed)") if NO3P else
       dict(gt="MAPQ ≥ 60 and ≥ 80% aligned (ground truth)", all="MAPQ ≥ 60 only", rem="reads removed by the 80% rule"))
ax.legend(handles=[Line2D([], [], marker="s", ls="", color="0.3", label=LAB["gt"]), *([] if NO3P else [Line2D([], [], marker="D", ls="", mfc="white", mec="0.3", mew=1.2, label="3′-segment set (sensitivity analysis)")]), Line2D([], [], marker="o", ls="", mfc="white", mec="0.3", mew=1.2, label=LAB["all"]), Line2D([], [], marker="x", ls="", color="0.35", label=LAB["rem"])], fontsize=F(7, 12), loc="lower right", handletextpad=0.6, labelspacing=0.45); ax.set_ylim(F(82, 78), 100.6)   # legend moved clear of the markers
(None if NEW17 else ax.set_title("Precision at the published settings, by read set" if NO3P else "Precision at the published settings, by ground-truth set", loc="left")); LETTER(ax, "H" if SWAP else "F")
# ---- G and H: the alignment requirement as a trade-off, both against the minimum share of the read that must be
# aligned (none, 50 to 90%), species reads with MAPQ >= 60 on the primary-alignment labels: G precision at the published settings
# (the default calls; as the per-band and threshold tables T95 define it), H the share of those reads the requirement keeps, per flow
# cell (it does not depend on the demultiplexer). The dotted line marks the 80% requirement used.
TH = [0.0, 0.5, 0.6, 0.7, 0.8, 0.9]; TL = ["none", "50", "60", "70", "80", "90"]
sp = (scp == "species") & (d.mapq.to_numpy() >= 60); frac = np.where(d.rlen.to_numpy() > 0, d.alen.to_numpy() / np.maximum(d.rlen.to_numpy(), 1), 0.0); rows_t = []
for model in mm.MODELS:
    c = call[model]
    for fc in mm.RUNS[model]:
        for t in TH:
            m = sp & (fcv == fc) & (frac >= t); inp = c[m] >= 0
            rows_t.append(dict(kind="precision", model=model, fc=fc, min_aligned_pct=100 * t, reads=int(m.sum()), precision=100 * (c[m] == exp_p[m]).sum() / inp.sum()))
for fc in mm.FCS:
    base = sp & (fcv == fc)
    for t in TH: rows_t.append(dict(kind="kept", model="", fc=fc, min_aligned_pct=100 * t, reads=int((base & (frac >= t)).sum()), kept_pct=100 * (base & (frac >= t)).sum() / base.sum()))
tt = pd.DataFrame(rows_t); tt.to_csv(os.path.join(OUTD, "S1_table_alignment_requirement_80pct.tsv"), sep="\t", index=False, float_format="%.4f")
ax = fig.add_subplot(gs[R_REQ, 0])
for model in mm.MODELS:
    for ri, fc in enumerate(mm.RUNS[model]):
        g = tt[(tt.kind == "precision") & (tt.model == model) & (tt.fc == fc)].sort_values("min_aligned_pct"); ax.plot(range(len(TH)), g.precision, color=mm.TOOL_COL[model], ls=mm.RUN_LS[ri], lw=1.5, marker=mm.RUN_MARK[ri], markersize=4.5)
ax.axvline(4, color=mm.REF_GREY, ls=":", lw=1.2, zorder=1); ax.set_xticks(range(len(TH))); ax.set_xticklabels(TL); ax.set_xlabel("Minimum share of the read that must be aligned (%)"); ax.set_ylabel(F("In-panel precision, species reads (%)", "In-panel precision,\nspecies reads (%)"))
ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2, label=m) for m in mm.MODELS] + [Line2D([], [], color="0.3", lw=1.5, marker="o", markersize=4.5, label="run 1"), Line2D([], [], color="0.3", lw=1.5, ls="--", marker="^", markersize=4.5, label="run 2")], fontsize=F(7.5, 12), loc="lower right", ncol=2, frameon=True, facecolor="white", edgecolor="none", framealpha=1); ax.set_ylim(F(97.9, 97.4), 100.05); ax.set_yticks(F([98.0, 98.5, 99.0, 99.5, 100.0], [97.5, 98.0, 98.5, 99.0, 99.5, 100.0]))   # room under the lowest line for the legend; one-decimal ticks keep the margins as October
(None if NEW17 else ax.set_title("Precision under different alignment requirements", loc="left")); LETTER(ax, "E" if SWAP else "G")
ax = fig.add_subplot(gs[R_REQ, 1])
for fc in mm.FCS:
    g = tt[(tt.kind == "kept") & (tt.fc == fc)].sort_values("min_aligned_pct"); ax.plot(range(len(TH)), g.kept_pct, color=mm.FC_COL[fc], lw=1.6, marker="o", markersize=4.5, label=fc)
ax.axvline(4, color=mm.REF_GREY, ls=":", lw=1.2, zorder=1); ax.set_xticks(range(len(TH))); ax.set_xticklabels(TL); ax.set_xlabel("Minimum share of the read that must be aligned (%)"); ax.set_ylabel("Species reads kept (%)")
ax.set_ylim(88, 100.5); ax.legend(fontsize=F(7.5, 12), loc="lower left"); (None if NEW17 else ax.set_title("Reads kept under different alignment requirements", loc="left")); LETTER(ax, "F" if SWAP else "H")
def ALIGN_LETTERS(fig):   # sweep: each row's letters level with the top of the row's highest title (two-line titles included)
    fig.canvas.draw(); r = fig.canvas.get_renderer(); rows = {}
    for ax, t in LETTERS: rows.setdefault(round(ax.get_position().y1, 3), []).append((ax, t))
    for items in rows.values():
        _tops = [tt.get_window_extent(r).y1 for ax, _ in items for tt in (ax.title, ax._left_title, ax._right_title) if tt.get_text()]
        if not _tops: continue   # a row with no titles: its letters stay where LETTER put them
        top = max(_tops)
        for ax, t in items: t.set_va("top"); t.set_y(ax.transAxes.inverted().transform((0, top))[1])
if SWEEP: ALIGN_LETTERS(fig)
out_png = os.environ.get("S1_OUT", os.path.join(mm.OUT, "FigS01_qc_ground_truth_sets.png")); out_png = out_png[:-4] + "_pre22nov.png" if (SWEEP and not SWAP) else (out_png[:-4] + "_prepct.png" if (SWAP and not PCT) else (out_png[:-4] + "_pre17dec.png" if (PCT and not NEW17) else (out_png[:-4] + "_pre19dec.png" if (NEW17 and not NEW19) else out_png))); fig.savefig(out_png, dpi=300, bbox_inches="tight"); fig.savefig(out_png[:-4] + ".pdf", bbox_inches="tight"); print("wrote S1_qc_reference_sets"); pd.set_option("display.width", 200); print(rs[rs.scope == "species"].pivot_table(index=["model", "fc"], columns="reference_set", values="precision").round(3).to_string())
