"""Supplementary Figure 6. Libraries in which the species reads of one sample are thinned."""
import numpy as np, pandas as pd
import mm_common as mm
plt = mm.style()
from matplotlib.lines import Line2D
t = pd.read_csv(mm.TAB + "/T80_composition_shift.tsv", sep="\t"); t["dev"] = t.achieved - t.target
FACT = [0.0, 10.0, 5.0, 2.0, 1.0, 0.5]          # 0 = as sequenced; the equal-shares scenario (factor 25) is not drawn here
t = t[t.factor.isin(FACT)]
fig, axes = plt.subplots(1, 3, figsize=(11.2, 4.1)); fig.subplots_adjust(left=0.07, right=0.985, top=0.88, bottom=0.2, wspace=0.3); v = {}
ax = axes[0]; p = t[t.rule == "published"]
for model in mm.MODELS:
    g = p[p.model == model].groupby("factor").agg(share=("share_of_library", "mean"), mean=("achieved", "mean"), lo=("achieved", "min"), hi=("achieved", "max")).loc[FACT]
    c_ = p[p.model == model].groupby(["fc", "rare_sample", "factor"]).agg(share=("share_of_library", "mean"), prec=("achieved", "mean"))
    ax.scatter(c_.share, c_.prec, s=9, color=mm.TOOL_COL[model], alpha=0.45, linewidth=0, zorder=2); ax.plot(g.share, g["mean"], color=mm.TOOL_COL[model], lw=1.8, label=model, zorder=3)
    for f, x in g.iterrows():
        v[f"published_{model}_f{f:g}_precision"] = float(x["mean"]); v[f"published_{model}_f{f:g}_precision_min"] = float(x.lo); v[f"published_f{f:g}_share"] = float(x.share)
ax.set_xscale("log"); ax.set_xticks([0.5, 1, 2, 5, 10, 25]); ax.set_xticklabels(["0.5", "1", "2", "5", "10", "25"]); ax.minorticks_off(); ax.invert_xaxis()
ax.set_xlabel("Share of the sample in the library (%)"); ax.set_ylabel("In-panel precision of its barcode (%)"); ax.set_ylim(20, 101); ax.legend(fontsize=7.5, loc="lower left")
ax.set_title("Published settings", loc="left"); mm.panel_letter(ax, "A", dx=-0.16)
RULES = [("read-off", "IVT read-off", dict(marker="o", mfc="white", mec="0.25")), ("abundance-corrected", "abundance-corrected", dict(marker="D", mfc="black", mec="black")),
         ("conservative", "conservative version", dict(marker="D", mfc="0.72", mec="0.25"))]
r = t[(t.rule != "published") & (t.scope == "rare sample") & (t.target == 99.0)]
ax = axes[1]
for rule, lab, sty in RULES:
    g = r[(r.rule == rule) & r.reached].groupby("factor").agg(share=("share_of_library", "mean"), mean=("achieved", "mean"), lo=("achieved", "min")).reindex(FACT).dropna()
    ax.plot(g.share, g["mean"], color="0.3", lw=1.0, markersize=6, label=lab, **sty); ax.plot(g.share, g.lo, color="0.6", lw=0.8, ls=":", markersize=0)
    c_ = r[(r.rule == rule) & r.reached].groupby(["model", "fc", "rare_sample", "factor"]).agg(share=("share_of_library", "mean"), prec=("achieved", "mean"))
    ax.scatter(c_.share, c_.prec, s=9, marker=sty["marker"], facecolor=sty["mfc"], edgecolor="0.5", linewidth=0.4, alpha=0.6, zorder=1)
ax.axhline(99, color=mm.REF_GREY, ls=":", lw=1.3); ax.set_xscale("log"); ax.set_xticks([0.5, 1, 2, 5, 10, 25]); ax.set_xticklabels(["0.5", "1", "2", "5", "10", "25"]); ax.minorticks_off(); ax.invert_xaxis()
ax.set_ylim(30, 101); ax.set_xlabel("Share of the sample in the library (%)"); ax.set_ylabel("Achieved precision, 99% target (%)"); ax.legend(fontsize=7, loc="lower left")
ax.set_title("WarpDemuX, calibrated cutoffs", loc="left"); mm.panel_letter(ax, "B", dx=-0.16)
ax = axes[2]
for rule, lab, sty in RULES[1:] + [("upper limit, pooled IVT", "upper 95% limit, both runs", dict(marker="s", mfc="0.9", mec="0.25"))]:
    g = r[r.rule == rule].groupby("factor").agg(share=("share_of_library", "mean"), found=("within_reach", lambda x: 100 * x.mean())).loc[FACT]     # The request within the rare sample's predicted reach
    ax.plot(g.share, g.found, color="0.3", lw=1.0, markersize=6, label=lab, **sty)
ax.set_xscale("log"); ax.set_xticks([0.5, 1, 2, 5, 10, 25]); ax.set_xticklabels(["0.5", "1", "2", "5", "10", "25"]); ax.minorticks_off(); ax.invert_xaxis(); ax.set_ylim(-4, 104)
ax.set_xlabel("Share of the sample in the library (%)"); ax.set_ylabel("Cases in which the request lay within reach (%)"); ax.legend(fontsize=7, loc="center right", bbox_to_anchor=(1.0, 0.58))
ax.set_title("Whether the target can be met", loc="left"); mm.panel_letter(ax, "C", dx=-0.16)
mm.save(fig, "FigS7_uneven_libraries")
s = pd.read_csv(mm.TAB + "/T81_composition_shift_summary.tsv", sep="\t")
key = {"read-off": "read_off", "abundance-corrected": "abundance_corrected", "abundance-corrected, first-order": "first_order", "conservative": "conservative",
       "conservative, first-order": "conservative_first_order", "upper limit": "upper_limit", "upper limit, pooled IVT": "upper_limit_pooled", "shipped thresholds": "shipped"}
for tag in ("", "_ivt_thinned"):
    s = pd.read_csv(mm.TAB + f"/T81_composition_shift_summary{tag}.tsv", sep="\t")
    for _, x in s.iterrows():
        k = f"{key[x.rule]}{tag}_{x.target:g}_f{x.factor:g}"
        for c in ("share", "combinations", "cutoff_returned", "within_reach_pct", "achieved_mean", "achieved_min", "short", "short_gt_1", "retention"):
            v[f"{k}_{c}"] = None if pd.isna(x[c]) else (int(x[c]) if c in ("combinations", "cutoff_returned", "short", "short_gt_1") else float(x[c]))
mm.register("uneven", v, "fS6_composition_shift.py")
print({k: round(x, 2) for k, x in v.items() if k.startswith("published_") and "min" not in k})
