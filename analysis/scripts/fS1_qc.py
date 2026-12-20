"""Supplementary Figure 1. Sequencing and mapping quality control; effect of the alignment requirement."""
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
import mm_common as mm
plt = mm.style()
d = mm.load(["fc", "scope", "ref", "ref_aln80", "ref_nofilter", "mapq", "qs", "rlen", "alen", "exp", "st_call", "st_q", "w4_def", "w10_def"])
rng = np.random.default_rng(42)
fig = plt.figure(figsize=(11.2, 12.6)); gs = fig.add_gridspec(4, 2, hspace=0.48, wspace=0.22, left=0.075, right=0.985, top=0.97, bottom=0.055)
ax1 = fig.add_subplot(gs[0, 0]); ax2 = fig.add_subplot(gs[0, 1]); v = {}
for fc in mm.FCS:
    x = d[d.fc == fc]; sub = x.sample(200_000, random_state=42)
    q = sub.qs.dropna().to_numpy(); g = np.linspace(0, 40, 400); ax1.plot(g, gaussian_kde(q)(g), color=mm.FC_COL[fc], lw=1.6, label=fc)
    L = np.log10(sub.rlen[sub.rlen > 0].to_numpy()); g2 = np.linspace(1, 5, 500); ax2.plot(g2, gaussian_kde(L)(g2), color=mm.FC_COL[fc], lw=1.6)
    v[f"median_q_{fc}"] = float(x.qs.median()); v[f"median_len_{fc}"] = float(x.rlen.median())
ax1.set_xlabel("Mean read quality score"); ax1.set_ylabel("Density"); ax1.set_title("Read quality, all basecalled reads", loc="left"); ax1.legend(fontsize=8); mm.panel_letter(ax1, "A", dx=-0.13)
ax2.set_xticks([1, 2, 3, 4, 5]); ax2.set_xticklabels(["10", "100", "1,000", "10,000", "100,000"]); ax2.set_xlabel("Read length (nt)"); ax2.set_ylabel("Density (per log10 nt)")
ax2.set_title("Read length, all basecalled reads", loc="left"); mm.panel_letter(ax2, "B", dx=-0.13)
rows = []
for k, scope in enumerate(("IVT", "species")):
    ax = fig.add_subplot(gs[1, k])
    for fc in mm.FCS:
        x = d[(d.fc == fc)]; n = len(x); mq = x.mapq[(x.scope == scope)].to_numpy()
        cnt = np.bincount(np.clip(mq, 0, 60), minlength=61); surv = mm.suf(cnt)
        ax.plot(range(61), 100 * surv / n, color=mm.FC_COL[fc], lw=1.6, label=fc)
        for t in (0, 20, 60): rows.append(dict(fc=fc, scope=scope, mapq_threshold=t, reads=int(surv[t]), pct_of_all_reads=100 * surv[t] / n, pct_of_mapped=100 * surv[t] / surv[0]))
    ax.set_xlabel("Minimum MAPQ"); ax.set_ylabel("Reads mapped (% of all reads)"); ax.set_title(f"Reads mapped to {'an IVT' if scope == 'IVT' else 'a species'}", loc="left"); ax.set_ylim(0, None)
    mm.panel_letter(ax, "CD"[k], dx=-0.13)
mq = pd.DataFrame(rows); mm.write_table(mq, "TS1_mapq_sweep")
# effect of the alignment requirement
call = {"SeqTagger": np.where((d.st_call >= 0) & (d.st_q >= 50), d.st_call, -1), "WDX4": d.w4_def.to_numpy(), "WDX10": d.w10_def.to_numpy()}
m60 = (d.scope.isin(["species", "IVT"]) & (d.mapq >= 60)).to_numpy(); ref = d.ref_aln80.to_numpy(); nof = d.ref_nofilter.to_numpy(); exp = d.exp.to_numpy(); rows = []     # the 80% rule by name
SET_KEY = {"MAPQ ≥ 60": "mapq60", "MAPQ ≥ 60 and ≥ 80% aligned": "aln80", "any primary alignment": "nofilter"}      # names of the reference sets (mm.REF_COLS); the build's own set is marked as primary
for model in mm.MODELS:
    c = call[model]
    for fc in mm.RUNS[model]:
        for scope in ("species", "IVT"):
            fs = (d.fc == fc).to_numpy() & (d.scope == scope).to_numpy(); base = fs & m60
            for name, m in (("MAPQ ≥ 60", base), ("MAPQ ≥ 60 and ≥ 80% aligned", base & ref), ("removed by the 80% rule", base & ~ref), ("any primary alignment", fs & nof)):
                inp = (c[m] >= 0); cor = (c[m] == exp[m])
                rows.append(dict(model=model, fc=fc, scope=scope, reference_set=name, primary=(SET_KEY.get(name) == mm.REF_SET), reads=int(m.sum()), retention=100 * inp.mean(), precision=100 * cor.sum() / inp.sum()))
rs = pd.DataFrame(rows); mm.write_table(rs, "TS2_reference_set_sensitivity")
ax = fig.add_subplot(gs[2, 0]); rem = rs[(rs.reference_set == "removed by the 80% rule") & (rs.model != "WDX10")]; tot = rs[(rs.reference_set == "MAPQ ≥ 60") & (rs.model != "WDX10")]
for k, scope in enumerate(("IVT", "species")):
    for j, fc in enumerate(mm.FCS):
        a = rem[(rem.fc == fc) & (rem.scope == scope)].reads.iloc[0]; b = tot[(tot.fc == fc) & (tot.scope == scope)].reads.iloc[0]
        ax.bar(k * 5 + j, 100 * a / b, color=mm.FC_COL[fc], width=0.8); ax.text(k * 5 + j, 100 * a / b + 0.08, f"{a:,}", ha="center", fontsize=6.5, rotation=90, va="bottom")
        v[f"removed80_{scope}_{fc}"] = int(a); v[f"removed80_pct_{scope}_{fc}"] = float(100 * a / b)
ax.set_xticks([1.5, 6.5]); ax.set_xticklabels(["IVT", "Species"]); ax.set_ylabel("MAPQ ≥ 60 reads removed (%)"); ax.set_ylim(0, 6.2); ax.grid(axis="x", visible=False)
ax.set_title("Reads removed by the alignment requirement", loc="left"); mm.panel_letter(ax, "E", dx=-0.13)
ax = fig.add_subplot(gs[2, 1]); k = 0; xt, xl = [], []
for model in mm.MODELS:
    for ri, fc in enumerate(mm.RUNS[model]):
        g = rs[(rs.model == model) & (rs.fc == fc) & (rs.scope == "species")].set_index("reference_set")
        ax.plot([k - 0.18, k + 0.18], [g.loc["MAPQ ≥ 60", "precision"], g.loc["MAPQ ≥ 60 and ≥ 80% aligned", "precision"]], color=mm.TOOL_COL[model], lw=1.2, zorder=2)
        ax.scatter(k - 0.18, g.loc["MAPQ ≥ 60", "precision"], marker="o", s=40, facecolor="white", edgecolor=mm.TOOL_COL[model], zorder=3)
        ax.scatter(k + 0.18, g.loc["MAPQ ≥ 60 and ≥ 80% aligned", "precision"], marker="o", s=40, color=mm.TOOL_COL[model], zorder=3)
        ax.scatter(k, g.loc["removed by the 80% rule", "precision"], marker="x", s=36, color="0.35", zorder=3)
        for name, key in (("MAPQ ≥ 60", "mapq60"), ("MAPQ ≥ 60 and ≥ 80% aligned", "ref"), ("removed by the 80% rule", "removed"), ("any primary alignment", "nofilter")):
            v[f"refset_{model}_{fc}_{key}_precision"] = float(g.loc[name, "precision"]); v[f"refset_{model}_{fc}_{key}_retention"] = float(g.loc[name, "retention"])
        xt.append(k); xl.append(f"{model}\n{fc}"); k += 1
ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=7.5); ax.set_ylabel("In-panel precision, species reads (%)"); ax.grid(axis="x", visible=False)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc="white", mec="0.3", label="MAPQ ≥ 60"), Line2D([], [], marker="o", ls="", mfc="0.3", mec="0.3", label="MAPQ ≥ 60 and ≥ 80% aligned"),
                   Line2D([], [], marker="x", ls="", color="0.35", label="reads removed by the rule")], fontsize=7.5, loc="center right", handletextpad=0.6, labelspacing=0.6)
ax.set_title("Precision at published settings under each reference set", loc="left"); mm.panel_letter(ax, "F", dx=-0.13)
af = pd.read_csv(mm.TAB + "/T95_precision_by_aligned_fraction.tsv", sep="\t"); at = pd.read_csv(mm.TAB + "/T95_precision_by_aligned_threshold.tsv", sep="\t")
LABF = ["<50", "50–60", "60–70", "70–80", "80–90", "90–95", "≥95"]
ax = fig.add_subplot(gs[3, 0])
for model in mm.MODELS:
    for ri, fc in enumerate(mm.RUNS[model]):
        g = af[(af.model == model) & (af.fc == fc)].set_index("aligned_pct").reindex(LABF)
        ax.plot(range(7), g.precision, color=mm.TOOL_COL[model], ls=mm.RUN_LS[ri], lw=1.5, marker=mm.RUN_MARK[ri], markersize=4.5)
ax.axvspan(3.5, 6.5, color="0.5", alpha=0.10, lw=0); ax.set_xticks(range(7)); ax.set_xticklabels(LABF); ax.set_xlabel("Share of the read that is aligned (%)"); ax.set_ylabel("In-panel precision, species reads (%)")
ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL[m], lw=2, label=m) for m in mm.MODELS], fontsize=7.5, loc="lower right"); ax.set_title("Precision by aligned share of the read", loc="left"); mm.panel_letter(ax, "G", dx=-0.13)
ax = fig.add_subplot(gs[3, 1])
for model in mm.MODELS:
    for ri, fc in enumerate(mm.RUNS[model]):
        g = at[(at.model == model) & (at.fc == fc)].sort_values("min_aligned_pct")
        ax.plot(range(len(g)), g.precision, color=mm.TOOL_COL[model], ls=mm.RUN_LS[ri], lw=1.5, marker=mm.RUN_MARK[ri], markersize=4.5)
PX = {"mapq60": 0, "aln80": 3, "aln90": 4, "aln95": 5}.get(mm.REF_SET)      # the build's own reference set
if PX is not None: ax.axvline(PX, color=mm.REF_GREY, ls=":", lw=1.2)
ax.set_xticks(range(6)); ax.set_xticklabels(["none", "50", "70", "80", "90", "95"]); ax.set_xlabel("Minimum share of the read that must be aligned (%)")
ax.set_ylabel("In-panel precision, species reads (%)"); ax.set_title("Precision under different alignment requirements", loc="left"); mm.panel_letter(ax, "H", dx=-0.13)
mm.save(fig, "FigS1_qc_reference_sets")
for model in mm.MODELS:
    g = rs[(rs.model == model) & (rs.scope == "species")]
    for name, key in (("MAPQ ≥ 60", "mapq60"), ("MAPQ ≥ 60 and ≥ 80% aligned", "ref"), ("removed by the 80% rule", "removed"), ("any primary alignment", "nofilter")):
        x = g[g.reference_set == name]; v[f"refset_{model}_{key}_precision_min"] = float(x.precision.min()); v[f"refset_{model}_{key}_precision_max"] = float(x.precision.max())
        v[f"refset_{model}_{key}_retention_min"] = float(x.retention.min()); v[f"refset_{model}_{key}_retention_max"] = float(x.retention.max())
for _, x in mq.iterrows(): v[f"mapq{x.mapq_threshold}_{x.scope}_{x.fc}_pct_of_mapped"] = float(x.pct_of_mapped); v[f"mapq{x.mapq_threshold}_{x.scope}_{x.fc}_reads"] = int(x.reads)
for scope in ("species", "IVT"):
    g = mq[(mq.scope == scope) & (mq.mapq_threshold == 60)]; v[f"mapq60_{scope}_pct_of_mapped_min"] = float(g.pct_of_mapped.min()); v[f"mapq60_{scope}_pct_of_mapped_max"] = float(g.pct_of_mapped.max())
    g = mq[(mq.scope == scope) & (mq.mapq_threshold == 20)]; v[f"mapq20_{scope}_pct_of_mapped_min"] = float(g.pct_of_mapped.min()); v[f"mapq20_{scope}_pct_of_mapped_max"] = float(g.pct_of_mapped.max())
mm.register("qc", v, "fS1_qc.py")
pd.set_option("display.width", 220); print(rs[rs.scope == "species"].round(3).to_string(index=False)); print({k: round(x, 2) for k, x in v.items() if k.startswith("median")})
