"""Figure 5. Calibration of WarpDemuX cutoffs with IVT reads."""
import numpy as np, pandas as pd
import mm_common as mm
plt = mm.style()
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
per = pd.read_csv(mm.TAB + "/T60_calibration_per_sample.tsv", sep="\t"); bt = pd.read_csv(mm.TAB + "/T66_calibration_bootstrap.tsv", sep="\t")
dp = pd.read_csv(mm.TAB + "/T67_spikein_depth.tsv", sep="\t"); des = pd.read_csv(mm.TAB + "/T11_design.tsv", sep="\t"); pt = pd.read_csv(mm.TAB + "/T51_operating_points.tsv", sep="\t")
RULES = ["read-off", "density-weighted", "abundance-corrected"]
RSTY = {"read-off": dict(marker="o", mfc="white", mec="0.25", label="IVT read-off"), "density-weighted": dict(marker="s", mfc="0.72", mec="0.25", label="density-weighted"),
        "abundance-corrected": dict(marker="D", mfc="black", mec="black", label="abundance-corrected")}
import mm_calib as mc
cubes = mm.load_cubes(); cmp_ = pd.read_csv(mm.TAB + "/T85_shipped_vs_rules_per_case.tsv", sep="\t")
fig = plt.figure(figsize=(11.2, 13.6))
gs = fig.add_gridspec(4, 12, height_ratios=[1.05, 1.0, 1.0, 0.95], hspace=0.5, wspace=2.2, left=0.07, right=0.985, top=0.975, bottom=0.055)

# ---------------- A schematic
ax = fig.add_subplot(gs[0, :5]); ax.set_axis_off(); ax.grid(False); ax.set_xlim(0, 10); ax.set_ylim(0, 4); mm.panel_letter(ax, "A", dx=-0.02, dy=0.98)
def box(x, y, w, h, text, fc="white", ec="0.4", fs=7.6, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08", fc=fc, ec=ec, lw=0.9))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else None, linespacing=1.25)
def arrow(x0, y0, x1, y1): ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=9, lw=0.9, color="0.3"))
box(0.1, 2.55, 2.3, 1.1, "IVT reads\nbarcode known", fc="0.93", bold=True); box(0.1, 0.35, 2.3, 1.1, "Species reads\nsample unknown", fc="0.93", bold=True)
box(3.2, 2.55, 2.9, 1.1, "How reads of each barcode are\nassigned, at every cutoff"); box(3.2, 0.35, 2.9, 1.1, "Reads assigned to each barcode,\ndivided by the share of its IVT reads\nassigned to it → size of each sample", fs=7.0)
box(7.0, 1.3, 2.9, 1.4, "Predicted precision of each\nbarcode at every cutoff\n→ lowest cutoff meeting target", ec="black")
arrow(2.45, 3.1, 3.15, 3.1); arrow(2.45, 0.9, 3.15, 0.9); arrow(6.15, 3.0, 6.95, 2.35); arrow(6.15, 1.0, 6.95, 1.65)
ax.set_title("Abundance-corrected calibration", loc="left", x=0.02)
# ---------------- B requested against achieved precision per sample (a17 sweep)
sw = pd.read_csv(mm.TAB + "/T86_target_sweep.tsv", sep="\t"); sw = sw[sw.returned]; K_FLOOR = mm.K_FLOOR      # the rows the rule returned; the floor per layout (20 in layout A, 10 in layout B)
sub = gs[0, 5:].subgridspec(2, 2, hspace=0.38, wspace=0.3)
for r_, model in enumerate(("WDX4", "WDX10")):
    for c_, fc in enumerate(mm.RUNS[model]):
        ax = fig.add_subplot(sub[r_, c_]); g = sw[(sw.model == model) & (sw.fc == fc)].sort_values("target")
        ax.fill_between([97, 100], [96.75, 99.75], [97, 100], color="0.9", lw=0); ax.plot([97, 100], [97, 100], ":", color="0.3", lw=0.9)
        for b in range(4): ax.plot(g.target, g[f"precision_{b}"], color=mm.BC_COL[b], lw=1.1, label=mm.SPECIES_COMMON[mm.SPECIES_AT[fc][b]])
        ax.plot(g.target, g.run_precision, color="black", lw=1.6, label="run")
        fl = g[g.min_leaked < K_FLOOR].target.min() if (g.min_leaked < K_FLOOR).any() else None
        if fl: ax.axvline(fl, color="0.5", ls="--", lw=0.9)
        ax.set_xlim(97, 100); ax.set_ylim(97, 100); ax.set_xticks([97, 98, 99, 100]); ax.set_yticks([97, 98, 99, 100]); ax.set_title(f"{model}, {fc}", fontsize=8.5, loc="left"); ax.grid(True, lw=0.4); ax.tick_params(labelsize=7.5)
        if c_ == 0: ax.set_ylabel("Achieved precision (%)", fontsize=8)
        if r_ == 1: ax.set_xlabel("Requested precision (%)", fontsize=8)
        ax.legend(fontsize=(5.8 if mm.LAYOUT == "A" else 6.6), loc="lower right", labelspacing=0.2, handlelength=1.4)
        if r_ == 0 and c_ == 0: mm.panel_letter(ax, "B", dx=-0.3, dy=1.12)
# ---------------- C per-sample precision, own-run IVT reads, with the original thresholds
OSTY = dict(marker="x", mfc="0.35", mec="0.35", label="original thresholds")
for r_, model in enumerate(("WDX4", "WDX10")):
    for c_, T in enumerate((99.0, 99.5)):
        ax = fig.add_subplot(gs[1 + r_, 6 * c_:6 * c_ + 6]); xt, xl = [], []
        for si, sp in enumerate(mm.SPECIES):
            for ri, fc in enumerate(mm.RUNS[model]):
                x0 = si * 2.35 + ri; b = mm.DESIGN[fc][sp]
                o = cmp_[(cmp_.model == model) & (cmp_.fc == fc) & (cmp_.target == T) & (cmp_["sample"] == sp) & (cmp_.setting == "original thresholds")]
                if len(o): ax.plot(x0 - 0.375, o.achieved.iloc[0], marker="x", color="0.35", markersize=6, mew=1.4, ls="", zorder=3)
                for k, rule in enumerate(RULES):
                    p = per[(per.model == model) & (per.fc == fc) & (per.rule == rule) & (per.source == "own run") & (per.target == T) & (per.panel_index == b)].iloc[0]
                    q = bt[(bt.model == model) & (bt.fc == fc) & (bt.rule == rule) & (bt.source == "own run") & (bt.target == T) & (bt.panel_index == b)].iloc[0]
                    xx = x0 + (k - 1) * 0.25 + 0.125
                    ax.plot([xx, xx], [q.lo, q.hi], color="0.35", lw=0.9, zorder=2)
                    ax.plot(xx, p.achieved, marker=RSTY[rule]["marker"], mfc=RSTY[rule]["mfc"], mec=RSTY[rule]["mec"], markersize=5.5, ls="", zorder=3)
                xt.append(x0); xl.append(f"{fc}\n{mm.PANEL_LABELS['WarpDemuX'][b]}")
            ax.text(si * 2.35 + 0.5, 1.02, mm.SPECIES_COMMON[sp].capitalize(), transform=ax.get_xaxis_transform(), ha="center", fontsize=8.5, fontweight="bold")
        ax.axhline(T, color=mm.REF_GREY, ls=":", lw=1.3); ax.axhspan(T - 0.25, T, color="0.5", alpha=0.13, lw=0)
        ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=8); ax.grid(axis="x", visible=False); ax.set_xlim(-0.7, 3 * 2.35 + 1.6)
        ax.set_ylim((96.3, 100.05) if T == 99.0 else (98.1, 100.05))
        for lab_, bidx in zip(ax.get_xticklabels(), [mm.DESIGN[fc][sp] for sp in mm.SPECIES for fc in mm.RUNS[model]]): lab_.set_color(mm.BC_COL[bidx])
        if c_ == 0: ax.set_ylabel(f"{model}\nachieved precision (%)")
        ax.text(0.99, 0.04, f"target {T:g}%", transform=ax.transAxes, ha="right", fontsize=8, color="0.25")
        if r_ == 0 and c_ == 0:
            mm.panel_letter(ax, "C", dx=-0.13, dy=1.10)
            ax.legend(handles=[Line2D([], [], ls="", markersize=6, marker="x", color="0.35", mew=1.4, label="original thresholds")] + [Line2D([], [], ls="", markersize=6, marker=v["marker"], mfc=v["mfc"], mec=v["mec"], label=v["label"]) for v in RSTY.values()], fontsize=7.5, loc="lower left", ncol=1)
# ---------------- D rule x source
w = per[per.model.isin(["WDX4", "WDX10"])]
for c_, T in enumerate((99.0, 99.5)):
    ax = fig.add_subplot(gs[3, 2 * c_:2 * c_ + 2]); srcs = ["own run", "other run", "pooled"]
    for rule in RULES:
        y = [w[(w.rule == rule) & (w.source == s) & (w.target == T)].groupby("model").deviation.apply(lambda v: np.mean(np.abs(v))).mean() for s in srcs]
        ax.plot(range(3), y, color="0.3", lw=1.0, marker=RSTY[rule]["marker"], mfc=RSTY[rule]["mfc"], mec=RSTY[rule]["mec"], markersize=6.5)
    ax.set_xticks(range(3)); ax.set_xticklabels(["own\nrun", "other\nrun", "both\npooled"], fontsize=7.5); ax.set_ylim(0, 0.95); ax.set_xlim(-0.4, 2.4); ax.grid(axis="x", visible=False)
    ax.set_title(f"target {T:g}%", fontsize=8.5)
    if c_ == 0: ax.set_ylabel("Mean absolute deviation\n(percentage points)"); mm.panel_letter(ax, "D", dx=-0.62, dy=1.10)
    if c_ == 1: ax.set_yticklabels([])
fig.text(0.215, 0.012, "Source of the IVT reads", ha="center", fontsize=9)
# ---------------- E retention against target
ax = fig.add_subplot(gs[3, 4:8]); xs = {99.0: 0, 99.5: 1, 99.9: 2}
for model in ("WDX4", "WDX10"):
    for ri, fc in enumerate(mm.RUNS[model]):
        for src, ls_, mf in (("own run", "-", mm.TOOL_COL[model]), ("other run", ":", "white")):
            g = per[(per.model == model) & (per.fc == fc) & (per.rule == "abundance-corrected") & (per.source == src)].drop_duplicates("target").sort_values("target")
            jit = {"WDX4": -0.12, "WDX10": 0.12}[model] + (-0.05 if src == "own run" else 0.05)
            ax.plot([xs[t] + jit for t in g.target], g.run_retention, color=mm.TOOL_COL[model], ls=ls_, lw=1.0, marker=mm.RUN_MARK[ri], mfc=mf, mec=mm.TOOL_COL[model], mew=1.2, markersize=6)
        d0 = pt[(pt.model == model) & (pt.fc == fc) & (pt.scope == "species") & (pt.setting == "original 99%")].iloc[0]
        ax.plot([-0.55 + {"WDX4": -0.05, "WDX10": 0.05}[model]], [d0.retention], marker=mm.RUN_MARK[ri], color=mm.TOOL_COL[model], mec="black", markersize=6, ls="")
ax.set_xticks([-0.55, 0, 1, 2]); ax.set_xticklabels(["published\nsetting", "99", "99.5", "99.9"], fontsize=7.5); ax.set_xlabel("Precision target (%)"); ax.set_ylabel("In-panel retention, run (%)")
ax.set_xlim(-0.85, 2.3); ax.set_ylim(20, 100); ax.grid(axis="x", visible=False); ax.axvline(-0.28, color="0.8", lw=0.8)
ax.legend(handles=[Line2D([], [], color=mm.TOOL_COL["WDX4"], lw=2, label="WDX4"), Line2D([], [], color=mm.TOOL_COL["WDX10"], lw=2, label="WDX10"),
                   Line2D([], [], color="0.3", lw=1.3, marker="o", label="IVT reads of the same run"), Line2D([], [], color="0.3", lw=1.3, ls=":", marker="o", mfc="white", label="IVT reads of the other run")], fontsize=7, loc="lower left")
ax.set_title("Retention at each target", loc="left"); mm.panel_letter(ax, "E", dx=-0.27, dy=1.10)
# ---------------- F depth
ax = fig.add_subplot(gs[3, 8:])
for rule in ("read-off", "abundance-corrected"):
    for ri, fc in enumerate(("FC1", "FC4")):
        g = dp[(dp.rule == rule) & (dp.target == 99.0) & (dp.fc == fc)].groupby("size").mean_abs_dev.mean()
        ax.plot(g.index, g.values, color="0.3", ls=mm.RUN_LS[ri], lw=1.1, marker=RSTY[rule]["marker"], mfc=RSTY[rule]["mfc"], mec=RSTY[rule]["mec"], markersize=6)
ax.set_xscale("log"); ax.set_xticks([1000, 2000, 5000, 10000, 20000, 40000, 80000]); ax.set_xticklabels(["1k", "2k", "5k", "10k", "20k", "40k", "80k"]); ax.minorticks_off()
ax.set_xlabel("IVT reference reads drawn"); ax.set_ylabel("Mean absolute deviation\n(percentage points)"); ax.set_ylim(0, 1.25)
ax.legend(handles=[Line2D([], [], color="0.3", lw=1.1, label="run 1 (FC1)"), Line2D([], [], color="0.3", lw=1.1, ls="--", label="run 2 (FC4)")], fontsize=7, loc="upper right", ncol=2, columnspacing=1.0, borderaxespad=0.2)
ax.set_title("Number of IVT reads, target 99%", loc="left"); mm.panel_letter(ax, "F", dx=-0.3, dy=1.10)
mm.save(fig, "Fig5_calibration")

# ---------------- numbers
v = {}
w = per[per.model.isin(["WDX4", "WDX10"])]
for rule in ["read-off", "density-weighted", "abundance-corrected", "combined"]:
    rk = rule.replace("-", "_")
    for src in ["own run", "other run", "pooled", "averaged"]:
        sk = src.replace(" ", "_")
        for T in (99.0, 99.5, 99.9):
            g = w[(w.rule == rule) & (w.source == src) & (w.target == T)]
            if not len(g): continue
            v[f"{rk}_{sk}_{T:g}_mean_abs_dev"] = float(g.groupby("model").deviation.apply(lambda x: np.mean(np.abs(x))).mean())
            v[f"{rk}_{sk}_{T:g}_short"] = int((g.deviation < -0.25).sum()); v[f"{rk}_{sk}_{T:g}_n"] = int(len(g)); v[f"{rk}_{sk}_{T:g}_worst"] = float(g.achieved.min()); v[f"{rk}_{sk}_{T:g}_best"] = float(g.achieved.max())
            v[f"{rk}_{sk}_{T:g}_retention"] = float(g.retention_of_sample.mean())
            runs = g.drop_duplicates(["model", "fc"]); v[f"{rk}_{sk}_{T:g}_run_precision_min"] = float(runs.run_precision.min()); v[f"{rk}_{sk}_{T:g}_run_precision_max"] = float(runs.run_precision.max())
            v[f"{rk}_{sk}_{T:g}_run_retention_min"] = float(runs.run_retention.min()); v[f"{rk}_{sk}_{T:g}_run_retention_max"] = float(runs.run_retention.max())
            for model in ("WDX4", "WDX10"):
                gm = g[g.model == model]; rm = gm.drop_duplicates("fc")
                v[f"{rk}_{sk}_{T:g}_{model}_mean_abs_dev"] = float(np.mean(np.abs(gm.deviation))); v[f"{rk}_{sk}_{T:g}_{model}_worst"] = float(gm.achieved.min()); v[f"{rk}_{sk}_{T:g}_{model}_best"] = float(gm.achieved.max())
                v[f"{rk}_{sk}_{T:g}_{model}_run_precision_min"] = float(rm.run_precision.min()); v[f"{rk}_{sk}_{T:g}_{model}_run_precision_max"] = float(rm.run_precision.max())
                v[f"{rk}_{sk}_{T:g}_{model}_run_retention_min"] = float(rm.run_retention.min()); v[f"{rk}_{sk}_{T:g}_{model}_run_retention_max"] = float(rm.run_retention.max())
        both = w[(w.rule == rule) & (w.source == src) & w.target.isin([99.0, 99.5])]
        if len(both):
            v[f"{rk}_{sk}_mean_abs_dev"] = float(both.groupby(["model", "target"]).deviation.apply(lambda x: np.mean(np.abs(x))).mean()); v[f"{rk}_{sk}_short"] = int((both.deviation < -0.25).sum()); v[f"{rk}_{sk}_n"] = int(len(both))
# by sample: read-off, own run, 99
g = w[(w.rule == "read-off") & (w.source == "own run") & (w.target == 99.0)]
for sp in mm.SPECIES:
    x = g[g["sample"] == sp]; v[f"readoff_99_{sp}_min"] = float(x.achieved.min()); v[f"readoff_99_{sp}_max"] = float(x.achieved.max()); v[f"readoff_99_{sp}_mean_dev"] = float(x.deviation.mean())
    for rule in ("density-weighted", "abundance-corrected"):
        y = w[(w.rule == rule) & (w.source == "own run") & (w.target == 99.0) & (w["sample"] == sp)]
        v[f"{rule.replace('-', '_')}_99_{sp}_min"] = float(y.achieved.min()); v[f"{rule.replace('-', '_')}_99_{sp}_max"] = float(y.achieved.max()); v[f"{rule.replace('-', '_')}_99_{sp}_mean_dev"] = float(y.deviation.mean())
for i in range(4):
    x = g[g.panel_index == i]; v[f"readoff_99_bc{i}_min"] = float(x.achieved.min()); v[f"readoff_99_bc{i}_max"] = float(x.achieved.max())
for _, x in dp.iterrows(): pass
for rule in ("read-off", "abundance-corrected", "conservative"):
    for T in (99.0, 99.5):
        for size in (1000, 2000, 5000, 10000, 20000, 40000, 80000):
            gg = dp[(dp.rule == rule) & (dp.target == T) & (dp["size"] == size)]
            v[f"depth_{rule.replace('-', '_')}_{T:g}_{size}_mean_abs_dev"] = float(gg.mean_abs_dev.mean()); v[f"depth_{rule.replace('-', '_')}_{T:g}_{size}_short_pct"] = float(gg.short_gt_0p25_pct.mean())
            v[f"depth_{rule.replace('-', '_')}_{T:g}_{size}_returned_pct"] = float(gg.cutoff_returned_pct.mean()); v[f"depth_{rule.replace('-', '_')}_{T:g}_{size}_within_reach_pct"] = float(gg.within_reach_pct.mean())
            for fc_ in ("FC1", "FC4"):
                g2 = gg[gg.fc == fc_]; v[f"depth_{rule.replace('-', '_')}_{T:g}_{size}_{fc_}_mean_abs_dev"] = float(g2.mean_abs_dev.mean()); v[f"depth_{rule.replace('-', '_')}_{T:g}_{size}_{fc_}_short_pct"] = float(g2.short_gt_0p25_pct.mean())
b = bt[(bt.source == "own run") & bt.target.isin([99.0, 99.5])]
for rule in RULES:
    for T in (99.0, 99.5):
        x = b[(b.rule == rule) & (b.target == T)]; v[f"boot_{rule.replace('-', '_')}_{T:g}_short_pct"] = float(x.short_gt_0p25_pct.mean()); v[f"boot_{rule.replace('-', '_')}_{T:g}_sd"] = float(x.sd.mean())
    for src in ("other run", "pooled"):
        for T in (99.0, 99.5):
            x = bt[(bt.source == src) & (bt.rule == rule) & (bt.target == T)]; v[f"boot_{rule.replace('-', '_')}_{src.replace(' ', '_')}_{T:g}_short_pct"] = float(x.short_gt_0p25_pct.mean())
mm.register("calib", v, "f06_calibration.py")
print({k: round(x, 3) for k, x in v.items() if k.endswith("_mean_abs_dev") and "depth" not in k and "WDX" not in k})
