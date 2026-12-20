"""Supplementary Figure 6. Checks behind IVT normalisation."""
import numpy as np, pandas as pd
import mm_common as mm, mm_calib as mc
plt = mm.style()
from matplotlib.lines import Line2D
cubes = mm.load_cubes(); per = pd.read_csv(mm.TAB + "/T60_calibration_per_sample.tsv", sep="\t")
ra = pd.read_csv(mm.TAB + "/T65_rate_agreement.tsv", sep="\t"); sm = pd.read_csv(mm.TAB + "/T64_pooling_explained.tsv", sep="\t"); bt = pd.read_csv(mm.TAB + "/T66_calibration_bootstrap.tsv", sep="\t")
fig = plt.figure(figsize=(11.2, 14.2)); gs = fig.add_gridspec(4, 3, hspace=0.5, wspace=0.4, left=0.075, right=0.985, top=0.97, bottom=0.055)
des = pd.read_csv(mm.TAB + "/T11_design.tsv", sep="\t")
# A rates
ax = fig.add_subplot(gs[0, 0]); g = ra[(ra.source == "own run") & (ra.cutoff == 0) & ~ra.on_target]
for model in ("WDX4", "WDX10"):
    x = g[g.model == model]; ax.scatter(x.ivt_rate, x.species_rate, s=26, color=mm.TOOL_COL[model], edgecolor="white", linewidth=0.4, label=model, zorder=3)
ax.plot([0.02, 3], [0.02, 3], color=mm.REF_GREY, ls=":", lw=1.2); ax.plot([0.02, 3], [0.04, 6], color="0.75", ls=":", lw=0.8); ax.plot([0.04, 3], [0.02, 1.5], color="0.75", ls=":", lw=0.8)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.02, 3); ax.set_ylim(0.02, 3); ax.set_xlabel("Rate measured on IVT reads (%)"); ax.set_ylabel("Rate measured on species reads (%)")
ax.set_title("Reads assigned to another barcode", loc="left"); ax.legend(fontsize=7.5, loc="upper left"); mm.panel_letter(ax, "A", dx=-0.22)
# B sensitivity
ax = fig.add_subplot(gs[0, 1]); g = ra[(ra.source == "own run") & (ra.cutoff == 0) & ra.on_target]
for model in ("WDX4", "WDX10"):
    x = g[g.model == model]; ax.scatter(x.ivt_rate, x.species_rate, s=30, color=mm.TOOL_COL[model], edgecolor="white", linewidth=0.4, zorder=3)
ax.plot([75, 100], [75, 100], color=mm.REF_GREY, ls=":", lw=1.2); ax.set_xlim(88, 98); ax.set_ylim(76, 98); ax.set_xlabel("Assigned to own barcode, IVT reads (%)"); ax.set_ylabel("Assigned to own barcode, species reads (%)")
ax.set_title("Reads assigned to their own barcode", loc="left"); mm.panel_letter(ax, "B", dx=-0.22)
# C abundance estimates
ax = fig.add_subplot(gs[0, 2]); rows = []
for model in ("WDX4", "WDX10"):
    D = mc.Data(cubes, model)
    for ri, fc in enumerate(D.runs):
        R = D.rates(model, fc, "own run"); true = 100 * D.nS[fc] / D.nS[fc].sum()
        for how in ("first-order", "matrix", "calls"):
            pi = D.abundance(fc, R[:, :, 0], how); est = 100 * pi / pi.sum()
            for b in range(4): rows.append(dict(model=model, fc=fc, method=how, panel_index=b, sample=mm.SPECIES_AT[fc][b], estimated_share=est[b], true_share=true[b], ratio=pi[b] / D.nS[fc][b]))
        pi = D.abundance(fc, R[:, :, 0], mc.SIZE_HOW); est = 100 * pi / pi.sum()
        ax.scatter(true, est, marker=mm.RUN_MARK[ri], s=36, color=mm.TOOL_COL[model], edgecolor="white", linewidth=0.4, zorder=3)
ab = pd.DataFrame(rows); mm.write_table(ab, "TS4_abundance_estimates")
ax.plot([10, 46], [10, 46], color=mm.REF_GREY, ls=":", lw=1.2); ax.set_xlim(10, 46); ax.set_ylim(10, 46); ax.set_xlabel("True share of species reads (%)"); ax.set_ylabel("Share estimated from the library's assignments (%)")
ax.set_title("Estimated and true sample shares", loc="left"); mm.panel_letter(ax, "C", dx=-0.22)
# D predicted vs achieved
ax = fig.add_subplot(gs[1, 0]); w = per[per.model.isin(["WDX4", "WDX10"]) & (per.source == "own run")]
for rule, mk, mf in (("read-off", "o", "white"), ("abundance-corrected", "D", "black")):
    x = w[w.rule == rule]; ax.scatter(x.predicted - x.target, x.achieved - x.target, marker=mk, s=24, facecolor=mf, edgecolor="0.2", linewidth=0.6, label="IVT read-off" if rule == "read-off" else rule, zorder=3)
ax.axhline(0, color=mm.REF_GREY, ls=":", lw=1.2); ax.set_xlabel("Predicted minus target (points)"); ax.set_ylabel("Achieved minus target (points)"); ax.set_xlim(-0.05, 0.75); ax.set_ylim(-2.6, 1.0)
ax.legend(fontsize=7.5, loc="lower right"); ax.set_title("Predicted and achieved precision", loc="left"); mm.panel_letter(ax, "D", dx=-0.22)
# E run-level precision cis/trans by target
ax = fig.add_subplot(gs[1, 1]); xs = {99.0: 0, 99.5: 1, 99.9: 2}
for model in ("WDX4", "WDX10"):
    for ri, fc in enumerate(mm.RUNS[model]):
        for src, ls_, mf in (("own run", "-", mm.TOOL_COL[model]), ("other run", ":", "white")):
            g = per[(per.model == model) & (per.fc == fc) & (per.rule == "abundance-corrected") & (per.source == src)].drop_duplicates("target").sort_values("target")
            ax.plot([xs[t] for t in g.target], g.run_precision, color=mm.TOOL_COL[model], ls=ls_, lw=1.3, marker=mm.RUN_MARK[ri], mfc=mf, mec=mm.TOOL_COL[model], markersize=5.5)
ax.plot([0, 1, 2], [99, 99.5, 99.9], color=mm.REF_GREY, ls=":", lw=1.4, marker="_", markersize=14); ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["99", "99.5", "99.9"]); ax.set_xlim(-0.3, 2.3)
ax.set_xlabel("Precision target (%)"); ax.set_ylabel("Species precision, run (%)"); ax.grid(axis="x", visible=False)
ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL["WDX4"], lw=2, label="WDX4"), Line2D([], [], color=mm.TOOL_COL["WDX10"], lw=2, label="WDX10"), Line2D([], [], color="0.3", lw=1.3, marker="o", label="IVT reads, same run"),
                   Line2D([], [], color="0.3", lw=1.3, ls=":", marker="o", mfc="white", label="IVT reads, other run")], fontsize=7, loc="lower right")
ax.set_title("Precision of the run", loc="left"); mm.panel_letter(ax, "E", dx=-0.22)
# F per-sample precision at 99.9
ax = fig.add_subplot(gs[1, 2]); k = 0
for rule, mk, mf in (("read-off", "o", "white"), ("density-weighted", "s", "0.72"), ("abundance-corrected", "D", "black")):
    x = w[(w.rule == rule) & (w.target == 99.9)]
    ax.scatter(np.full(len(x), k) + np.linspace(-0.25, 0.25, len(x)), x.achieved, marker=mk, s=22, facecolor=mf, edgecolor="0.2", linewidth=0.6, zorder=3); k += 1
ax.axhline(99.9, color=mm.REF_GREY, ls=":", lw=1.3); ax.set_xticks(range(3)); ax.set_xticklabels(["IVT\nread-off", "density-\nweighted", "abundance-\ncorrected"], fontsize=7.5); ax.set_xlim(-0.6, 2.6); ax.grid(axis="x", visible=False)
ax.set_ylabel("Achieved precision per sample (%)"); ax.set_title("Target 99.9%", loc="left"); mm.panel_letter(ax, "F", dx=-0.22)
# G pooling: size-matched
ax = fig.add_subplot(gs[2, 0]); a = sm.groupby(["pool", "size"], sort=False).mean_abs_dev.mean()
lab = [("own run", "own size", "own run"), ("other run", "own size", "other run,\nsame number\nof reads"), ("pooled", "own size", "both pooled,\nsame number\nof reads"), ("pooled", "full size", "both pooled,\nall reads")]
ax.bar(range(4), [a[(p, s)] for p, s, _ in lab], color=["0.35", "0.55", "0.55", "0.75"], width=0.62); ax.set_xticks(range(4)); ax.set_xticklabels([l for _, _, l in lab], fontsize=6.6); ax.grid(axis="x", visible=False)
ax.set_ylabel("Mean absolute deviation,\nmean of 300 draws (points)"); ax.set_title("Source and number of IVT reads", loc="left"); mm.panel_letter(ax, "G", dx=-0.22)
# H bootstrap spread by source
ax = fig.add_subplot(gs[2, 1]); b = bt[bt.rule == "abundance-corrected"]; k = 0
for T, col in ((99.0, "0.3"), (99.5, "0.65")):
    y = [b[(b.source == s) & (b.target == T)].short_gt_0p25_pct.mean() for s in ("own run", "other run", "pooled")]
    ax.bar(np.arange(3) + (k - 0.5) * 0.36, y, width=0.34, color=col, label=f"target {T:g}%"); k += 1
ax.set_xticks(range(3)); ax.set_xticklabels(["own run", "other run", "both pooled"], fontsize=8); ax.set_ylabel("Resampled cases short by > 0.25 points (%)"); ax.legend(fontsize=7.5); ax.grid(axis="x", visible=False)
ax.set_title("Resampled IVT reads", loc="left"); mm.panel_letter(ax, "H", dx=-0.22)
# I abundance source
ax = fig.add_subplot(gs[2, 2]); rows = []
for how, label in (("matrix", "simultaneous\nequations (as used)"), ("first-order", "assigned reads ÷\nIVT rate"), ("calls", "assigned\nreads alone"), ("true", "true sizes")):
    dev = []
    for model in ("WDX4", "WDX10"):
        D = mc.Data(cubes, model)
        for fc in D.runs:
            P, Gd = mc.predict(D, fc, "abundance-corrected", "own run", abundance=how)
            for T in (99.0, 99.5): dev += list(np.array(mc.evaluate(D, fc, mc.select(P, Gd, T))["precision"]) - T)
    dev = np.array(dev); rows.append(dict(abundance_from=how, label=label, mean_abs_dev=np.mean(np.abs(dev)), short_gt_0p25=int((dev < -0.25).sum()), n=len(dev)))
ab2 = pd.DataFrame(rows); mm.write_table(ab2.drop(columns="label"), "TS5_abundance_source")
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
mm.write_table(ab2.drop(columns="label"), "TS5_abundance_source")
ax.bar(range(len(ab2)), ab2.mean_abs_dev, color=["black", "0.45", "0.45", "0.7", "0.85", "0.85"], width=0.62); ax.set_xticks(range(len(ab2))); ax.set_xticklabels(ab2.label, fontsize=6.5, rotation=35, ha="right", rotation_mode="anchor"); ax.grid(axis="x", visible=False)
ax.set_ylabel("Mean absolute deviation (points)"); ax.set_title("Source of the sample sizes", loc="left"); mm.panel_letter(ax, "I", dx=-0.22)
# J composition of each library (IVT share against species share)
ax = fig.add_subplot(gs[3, 0])
for _, x in des.iterrows():
    ri = mm.RUNS["WDX4" if x.workflow == "WarpDemuX" else "SeqTagger"].index(x.flow_cell)
    ax.scatter(x.IVT_share, x.species_share, marker=mm.RUN_MARK[ri], s=44, color=mm.FC_COL[x.flow_cell], edgecolor="white", linewidth=0.5, zorder=3)
ax.plot([10, 47], [10, 47], color=mm.REF_GREY, ls=":", lw=1.2)
for sp, (xx, yy) in {"ATH": (27.5, 41.5), "HSAP": (40.0, 14.0), "MMUS": (11.5, 11.0), "SCER": (11.0, 23.5)}.items(): ax.text(xx, yy, mm.SPECIES_COMMON[sp], fontsize=8.5, color="black")
ax.set_xlim(10, 50); ax.set_ylim(8, 47); ax.set_xlabel("Share of IVT reads (%)"); ax.set_ylabel("Share of species reads (%)"); ax.set_title("Composition of each library", loc="left")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=mm.FC_COL[f], label=f, markersize=6) for f in mm.FCS], fontsize=7, loc="upper left", ncol=2, columnspacing=0.6, handletextpad=0.1, borderaxespad=0.2)
mm.panel_letter(ax, "J", dx=-0.22)
# K, L predicted against achieved precision at every cutoff, all barcodes, both runs: read-off and abundance-corrected
for k_, (rule, letter, title) in enumerate((("read-off", "K", "IVT read-off, every cutoff"), ("abundance-corrected", "L", "IVT normalisation, every cutoff"))):
    ax = fig.add_subplot(gs[3, 1 + k_])
    for model in ("WDX4", "WDX10"):
        D = mc.Data(cubes, model)
        for fc in mm.RUNS[model]:
            cv = mc.curves(D, fc, rule, "own run")
            for b in range(4):
                ok = cv[b]["ok"]; ax.scatter(cv[b]["achieved"][ok], cv[b]["predicted"][ok], s=4, color=mm.TOOL_COL[model], alpha=0.35, linewidth=0)
    ax.plot([96, 100], [96, 100], color=mm.REF_GREY, ls=":", lw=1.2); ax.set_xlim(96, 100.05); ax.set_ylim(96, 100.05)
    ax.set_xlabel("Achieved precision (%)"); ax.set_ylabel("Predicted precision (%)" if k_ == 0 else ""); ax.set_title(title, loc="left"); mm.panel_letter(ax, letter, dx=-0.22)
    if k_ == 0: ax.legend(handles=[Line2D([], [], marker="o", ls="", color=mm.TOOL_COL[m], label=m, markersize=5) for m in ("WDX4", "WDX10")], fontsize=7.5, loc="upper left")
mm.save(fig, "FigS6_calibration_checks")
v = {}
off = ra[~ra.on_target & (ra.source == "own run") & (ra.cutoff == 0)]; ratio = off.species_rate / off.ivt_rate
v["rates_off_ratio_median"] = float(ratio.median()); v["rates_off_ratio_q1"] = float(ratio.quantile(0.25)); v["rates_off_ratio_q3"] = float(ratio.quantile(0.75)); v["rates_off_within_2fold"] = int(((ratio > 0.5) & (ratio < 2)).sum()); v["rates_off_n"] = int(len(ratio))
v["rates_off_ratio_max"] = float(ratio.max()); v["rates_off_median_ivt_reads"] = float(off.ivt_reads.median()); v["rates_off_min_ivt_reads"] = float(off.ivt_reads.min())
on = ra[ra.on_target & (ra.source == "own run") & (ra.cutoff == 0)]; dd = on.species_rate - on.ivt_rate
v["rates_on_diff_mean"] = float(dd.mean()); v["rates_on_diff_min"] = float(dd.min()); v["rates_on_diff_max"] = float(dd.max()); v["rates_on_ivt_min"] = float(on.ivt_rate.min()); v["rates_on_ivt_max"] = float(on.ivt_rate.max())
f = ab[ab.method == mc.SIZE_HOW]; v["abund_ratio_min"] = float(f.ratio.min()); v["abund_ratio_max"] = float(f.ratio.max()); v["abund_share_maxdiff"] = float((f.estimated_share - f.true_share).abs().max())
for _, x in ab2.iterrows(): v[f"abund_source_{x.abundance_from.replace('-', '_')}_mean_abs_dev"] = float(x.mean_abs_dev); v[f"abund_source_{x.abundance_from.replace('-', '_')}_short"] = int(x.short_gt_0p25)
for (p, s), val in a.items(): v[f"pooling_{p.replace(' ', '_')}_{s.replace(' ', '_')}_mean_abs_dev"] = float(val)
mm.register("calibcheck", v, "fS5_calibration_supp.py")
print({k: (round(x, 3) if isinstance(x, float) else x) for k, x in v.items()})
