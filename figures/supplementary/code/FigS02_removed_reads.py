"""Supplementary Figure 2, "Reads removed by the 80% rule and its effect on measured precision"."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mm_common as mm; os.makedirs(mm.OUT, exist_ok=True)
plt = mm.style()
from matplotlib.lines import Line2D
plt.rcParams.update({"font.size": 12, "axes.titlesize": 13.5, "axes.labelsize": 13, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "font.family": "Arial"})   # as Supplementary Figure 1: Arial, nothing under 7 pt when printed 17.5 cm wide
def LETTER(ax, letter, dx=-0.13, dy=1.06): ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left")
OUT_PNG = os.environ.get("S2_OUT", os.path.join(mm.OUT, "FigS02_removed_reads.png")); OUTD = os.path.dirname(OUT_PNG)
d = mm.load(["fc", "scope_primary", "exp_primary", "ref_aln80", "mapq", "rlen", "alen", "st_call", "st_q", "w4_def", "w10_def"])
# ---- the read sets at the published settings: unique mapping alone, with the 80% rule, and the reads the rule removes
call = {"SeqTagger": np.where((d.st_call >= 0) & (d.st_q >= 50), d.st_call, -1), "WDX4": d.w4_def.to_numpy(), "WDX10": d.w10_def.to_numpy()}
scp = d.scope_primary.astype(str).to_numpy(); exp_p = d.exp_primary.to_numpy(); fcv = d.fc.astype(str).to_numpy()
m60 = np.isin(scp, ["species", "IVT"]) & (d.mapq.to_numpy() >= 60); r80 = d.ref_aln80.to_numpy(); rows = []
for model in mm.MODELS:
    c = call[model]
    for fc in mm.RUNS[model]:
        for scope in ("species", "IVT"):
            base = (fcv == fc) & (scp == scope) & m60
            for name, m in (("Unique mapping only", base), ("Unique mapping with 80% minimum mapping", base & r80), ("removed by the 80% rule", base & ~r80)):
                inp = (c[m] >= 0); cor = (c[m] == exp_p[m]); rows.append(dict(model=model, fc=fc, scope=scope, reference_set=name, reads=int(m.sum()), retention=100 * inp.mean(), precision=100 * cor.sum() / inp.sum()))
rs = pd.DataFrame(rows); rs.to_csv(os.path.join(OUTD, "S2_table_read_sets_80pct.tsv"), sep="\t", index=False)
# ---- the minimum share of the read that must be aligned (none, 50 to 90%), species reads with MAPQ >= 60: precision at the
# published settings per model and run, and the share of those reads kept per flow cell (which does not depend on the demultiplexer)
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
tt = pd.DataFrame(rows_t); tt.to_csv(os.path.join(OUTD, "S2_table_alignment_requirement_80pct.tsv"), sep="\t", index=False, float_format="%.4f")
# ---- the figure: two rows, with the panel size and the margins (in inches) of Supplementary Figure 1
_h = 12.35 * (0.97 - 0.055) / (4 + 3 * 0.45); _top, _bot = 12.35 * 0.03, 12.35 * 0.055; _H = 2 * _h + 0.45 * _h + _top + _bot
fig = plt.figure(figsize=(11.2, _H)); gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.26, left=0.075, right=0.985, top=1 - _top / _H, bottom=_bot / _H)
# A: reads removed by the 80% rule, per flow cell (each flow cell once: its row under WDX4 or SeqTagger)
ax = fig.add_subplot(gs[0, 0]); rem = rs[(rs.reference_set == "removed by the 80% rule") & (rs.model != "WDX10")]; tot = rs[(rs.reference_set == "Unique mapping only") & (rs.model != "WDX10")]
for k, scope in enumerate(("IVT", "species")):
    for j, fc in enumerate(mm.FCS):
        a = rem[(rem.fc == fc) & (rem.scope == scope)].reads.iloc[0]; b = tot[(tot.fc == fc) & (tot.scope == scope)].reads.iloc[0]
        ax.bar(k * 5 + j, 100 * a / b, color=mm.FC_COL[fc], width=0.8)
ax.set_xticks([1.5, 6.5]); ax.set_xticklabels(["IVT", "Species"]); ax.set_ylabel("MAPQ ≥ 60 reads\nremoved (%)"); ax.set_ylim(0, 5); ax.grid(axis="x", visible=False); LETTER(ax, "A")
# B: precision under unique mapping alone and with the 80% rule, and of the reads the rule removes
ax = fig.add_subplot(gs[0, 1]); k = 0; xt, xl = [], []
STY = {"Unique mapping only": dict(marker="o", facecolor="white", dx=-0.15), "Unique mapping with 80% minimum mapping": dict(marker="s", facecolor=None, dx=0.15)}   # the 80% set filled (the ground truth), the other hollow
for model in mm.MODELS:
    for ri, fc in enumerate(mm.RUNS[model]):
        g = rs[(rs.model == model) & (rs.fc == fc) & (rs.scope == "species")].set_index("reference_set")
        for name, st in STY.items(): ax.scatter(k + st["dx"], g.loc[name, "precision"], marker=st["marker"], s=40, facecolor=(st["facecolor"] or mm.TOOL_COL[model]), edgecolor=mm.TOOL_COL[model], linewidth=1.2, zorder=3)
        ax.scatter(k + 0.15, g.loc["removed by the 80% rule", "precision"], marker="x", s=36, color="0.35", zorder=3)
        xt.append(k); xl.append(f"{model}\n{fc}"); k += 1
ax.set_xticks(xt); ax.set_xticklabels([l_.split("\n")[1] for l_ in xl])   # the flow cell under each column, each model named once under its pair
for model in mm.MODELS: ax.annotate(model, xy=(np.mean([x_ for x_, l_ in zip(xt, xl) if l_.split("\n")[0] == model]), 0), xycoords=("data", "axes fraction"), xytext=(0, -22), textcoords="offset points", ha="center", va="top", fontsize=12.5)
ax.set_ylabel("In-panel precision,\nspecies reads (%)"); ax.grid(axis="x", visible=False)
ax.legend(handles=[Line2D([], [], marker="s", ls="", color="0.3", label="MAPQ ≥ 60, ≥ 80% aligned (ground truth)"), Line2D([], [], marker="o", ls="", mfc="white", mec="0.3", mew=1.2, label="MAPQ ≥ 60, any aligned share"), Line2D([], [], marker="x", ls="", color="0.35", label="MAPQ ≥ 60, < 80% aligned (removed)")], fontsize=12, loc="lower right", handletextpad=0.6, labelspacing=0.45); ax.set_ylim(78, 100.6); LETTER(ax, "B")
# C: precision at the published settings against the minimum aligned share; the dotted line marks the 80% used
ax = fig.add_subplot(gs[1, 0])
for model in mm.MODELS:
    for ri, fc in enumerate(mm.RUNS[model]):
        g = tt[(tt.kind == "precision") & (tt.model == model) & (tt.fc == fc)].sort_values("min_aligned_pct"); ax.plot(range(len(TH)), g.precision, color=mm.TOOL_COL[model], ls=mm.RUN_LS[ri], lw=1.5, marker=mm.RUN_MARK[ri], markersize=4.5)
ax.axvline(4, color=mm.REF_GREY, ls=":", lw=1.2, zorder=1); ax.set_xticks(range(len(TH))); ax.set_xticklabels(TL); ax.set_xlabel("Minimum share of the read that must be aligned (%)"); ax.set_ylabel("In-panel precision,\nspecies reads (%)")
ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2, label=m) for m in mm.MODELS] + [Line2D([], [], color="0.3", lw=1.5, marker="o", markersize=4.5, label="run 1"), Line2D([], [], color="0.3", lw=1.5, ls="--", marker="^", markersize=4.5, label="run 2")], fontsize=12, loc="lower right", ncol=2, frameon=True, facecolor="white", edgecolor="none", framealpha=1); ax.set_ylim(97.4, 100.05); ax.set_yticks([97.5, 98.0, 98.5, 99.0, 99.5, 100.0]); LETTER(ax, "C")   # room under the lowest line for the key
# D: the share of the MAPQ >= 60 species reads kept against the minimum aligned share, per flow cell
ax = fig.add_subplot(gs[1, 1])
for fc in mm.FCS:
    g = tt[(tt.kind == "kept") & (tt.fc == fc)].sort_values("min_aligned_pct"); ax.plot(range(len(TH)), g.kept_pct, color=mm.FC_COL[fc], lw=1.6, marker="o", markersize=4.5, label=fc)
ax.axvline(4, color=mm.REF_GREY, ls=":", lw=1.2, zorder=1); ax.set_xticks(range(len(TH))); ax.set_xticklabels(TL); ax.set_xlabel("Minimum share of the read that must be aligned (%)"); ax.set_ylabel("Species reads kept (%)"); ax.set_ylim(88, 100.5); ax.legend(fontsize=12, loc="lower left"); LETTER(ax, "D")
fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight"); fig.savefig(OUT_PNG[:-4] + ".pdf", bbox_inches="tight"); print("wrote", OUT_PNG)
print(rs[rs.scope == "species"].pivot_table(index=["model", "fc"], columns="reference_set", values="precision").round(3).to_string())
