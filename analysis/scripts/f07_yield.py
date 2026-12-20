"""Figure 7. What the settings deliver: reads assigned across ALL reads, agreement between the two WarpDemuX models,
and per-sample recovery and precision. Settings: published; IVT read-off; abundance-corrected (own-run IVTs, 99% target)."""
import numpy as np, pandas as pd
import mm_common as mm
plt = mm.style()
from matplotlib.lines import Line2D
cubes = mm.load_cubes(); H, HALL, N, NALL = cubes["H"], cubes["HALL"], cubes["N"], cubes["NALL"]
per = pd.read_csv(mm.TAB + "/T60_calibration_per_sample.tsv", sep="\t")
T = 99.0
def cutoffs(model, fc, rule, source="own run"):
    g = per[(per.model == model) & (per.fc == fc) & (per.rule == rule) & (per.source == source) & (per.target == T)].sort_values("panel_index")
    sc = 10.0 if model == "SeqTagger" else 1000.0
    return [int(round(c * sc)) for c in g.cutoff]
def published(model):
    if model == "WDX4": return [int(round(mm.WDX4_CUTS[b][mm.WDX4_TIERS.index(99.0)] * 1000)) for b in mm.WDX_BC]
    if model == "WDX10": return [int(round(mm.WDX10_CUTS[b] * 1000)) for b in mm.WDX_BC]
    return [500] * 4
SETTINGS = ["published", "read-off", "abundance-corrected"]          # drawn in the figure below; "no cutoff" is tabulated and registered as well
rows, rec = [], []
for model in mm.MODELS:
    for ri, fc in enumerate(mm.RUNS[model]):
        call_all = mm.suf(HALL[(model, fc)]).astype(float); S = mm.suf(H[(model, fc, "species")]).astype(float); n = N[(fc, "species")].astype(float)
        for setting in SETTINGS + ["no cutoff"]:
            q = published(model) if setting == "published" else ([0] * 4 if setting == "no cutoff" else cutoffs(model, fc, setting))
            assigned = sum(call_all[b, q[b]] for b in range(4))
            ref_assigned = sum(S[:, b, q[b]].sum() for b in range(4)); ref_correct = sum(S[b, b, q[b]] for b in range(4))
            if setting == "published":          # the tool's own default calls, not the reconstruction from raw predictions
                assigned = float(HALL[(model, fc, "default")][:4].sum()); t = H[(model, fc, "species", "default")]
                ref_assigned = float(t[:, :4].sum()); ref_correct = float(np.trace(t[:, :4]))
            rows.append(dict(model=model, fc=fc, run=ri + 1, setting=setting, cutoffs=",".join(f"{x / (10 if model == 'SeqTagger' else 1000):g}" for x in q), all_reads=NALL[fc],
                             assigned_all_reads=assigned, assigned_pct_of_all=100 * assigned / NALL[fc], species_reference_reads=n.sum(),
                             run_precision=100 * ref_correct / ref_assigned, run_retention=100 * ref_assigned / n.sum()))
            for b in range(4):
                sp = mm.SPECIES_AT[fc][b]; kept = sum(S[b, j, q[j]] for j in range(4)); cor = S[b, b, q[b]]; tot = S[:, b, q[b]].sum()
                if setting == "published":
                    t = H[(model, fc, "species", "default")]; kept = t[b, :4].sum(); cor = t[b, b]; tot = t[:, b].sum()
                rec.append(dict(model=model, fc=fc, run=ri + 1, setting=setting, panel_index=b, sample=sp, recovery=100 * cor / n[b], retention=100 * kept / n[b],
                                precision=100 * cor / tot))
y = pd.DataFrame(rows); base = y[y.setting == "published"].set_index(["model", "fc"]).assigned_all_reads
y["gain_vs_published_pct"] = [100 * (x.assigned_all_reads / base[(x.model, x.fc)] - 1) for _, x in y.iterrows()]
mm.write_table(y, "T70_yield_all_reads"); r = pd.DataFrame(rec); mm.write_table(r, "T71_recovery_per_sample")

# ---- agreement between WDX4 and WDX10 on the same reads (all reads of FC1 and FC4)
cols = ["fc", "ref", "w4_def", "w10_def"] + [f"{t}_{k}" for t in ("w4", "w10") for k in ("has", "arg", "conf", "p1", "prej")]
d = mm.load(cols, fcs=["FC1", "FC4"]); num2idx = np.full(64, -1); num2idx[mm.WDX_BC] = np.arange(4)
ag = []
for setting in SETTINGS:
    tot = dict(both=0, only_WDX4=0, only_WDX10=0, neither=0, same_barcode=0)
    for fc in ("FC1", "FC4"):
        x = d[d.fc == fc]; call = {}
        for model, tag in mm.TAG.items():
            conf = x[f"{tag}_conf"].to_numpy(); arg = x[f"{tag}_arg"].to_numpy().astype(int)
            usable = x[f"{tag}_has"].to_numpy() & (x[f"{tag}_p1"].to_numpy() > x[f"{tag}_prej"].to_numpy()) & ~np.isnan(conf) & (arg >= 0)
            idx = np.where(usable, num2idx[np.clip(arg, 0, 63)], -1)
            q = np.array((published(model) if setting == "published" else cutoffs(model, fc, setting)) + [10**6])
            b = np.clip(np.round(np.nan_to_num(conf) * 1000).astype(int), 0, 1000)
            call[model] = np.where((idx >= 0) & (b >= q[idx]), idx, -1)
            if setting == "published":
                dcall = x[f"{tag}_def"].to_numpy().astype(int); call[model] = np.where(dcall >= 0, dcall, -1)
        a, c = call["WDX4"] >= 0, call["WDX10"] >= 0
        tot["both"] += int((a & c).sum()); tot["only_WDX4"] += int((a & ~c).sum()); tot["only_WDX10"] += int((~a & c).sum()); tot["neither"] += int((~a & ~c).sum())
        tot["same_barcode"] += int((a & c & (call["WDX4"] == call["WDX10"])).sum())
    tot["setting"] = setting; tot["overlap_pct"] = 100 * tot["both"] / (tot["both"] + tot["only_WDX4"] + tot["only_WDX10"]); tot["same_barcode_pct_of_both"] = 100 * tot["same_barcode"] / tot["both"]
    ag.append(tot)
ag = pd.DataFrame(ag); mm.write_table(ag, "T72_wdx_model_agreement"); del d

fig = plt.figure(figsize=(11.2, 8.6)); gs = fig.add_gridspec(2, 12, hspace=0.4, wspace=3.0, left=0.075, right=0.985, top=0.95, bottom=0.10, height_ratios=[1, 1.05])
SHADE = {"published": 1.0, "read-off": 0.55, "abundance-corrected": 0.28}; HATCH = {"published": None, "read-off": None, "abundance-corrected": "///"}
LAB = {"published": "published setting", "read-off": "IVT read-off, 99%", "abundance-corrected": "IVT normalisation, 99%"}
ax = fig.add_subplot(gs[0, :7]); yy = 0; yt, yl = [], []
for model in ["SeqTagger", "WDX4", "WDX10"]:
    for fc in mm.RUNS[model]:
        for k, setting in enumerate(SETTINGS):
            x = y[(y.model == model) & (y.fc == fc) & (y.setting == setting)].iloc[0]
            ax.barh(yy + k * 0.26, x.assigned_all_reads / 1e6, height=0.24, color=mm.TOOL_COL[model], alpha=SHADE[setting] if setting != "abundance-corrected" else 0.28, hatch=HATCH[setting], edgecolor=mm.TOOL_COL[model], linewidth=0.6)
            ax.text(x.assigned_all_reads / 1e6 + 0.04, yy + k * 0.26, f"{x.assigned_all_reads / 1e6:.2f}" + ("" if setting == "published" else f"  ({x.gain_vs_published_pct:+.1f}%)"), va="center", fontsize=7)
        yt.append(yy + 0.26); yl.append(f"{model}, {fc}"); yy += 1.05
ax.set_yticks(yt); ax.set_yticklabels(yl); ax.invert_yaxis(); ax.set_xlabel("Reads assigned to a loaded barcode, all reads (millions)"); ax.set_xlim(0, 6.2); ax.grid(axis="y", visible=False)
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc="0.35", alpha=SHADE[s] if s != "abundance-corrected" else 0.28, hatch=HATCH[s], ec="0.35") for s in SETTINGS], labels=[LAB[s] for s in SETTINGS], fontsize=7.5, loc="upper center", bbox_to_anchor=(0.45, -0.2), ncol=3, columnspacing=1.0)
ax.set_title("Assignment yield", loc="left"); mm.panel_letter(ax, "A", dx=-0.22)
ax = fig.add_subplot(gs[0, 7:]); cols_ = [("both", "0.35", "both models"), ("only_WDX4", mm.TOOL_COL["WDX4"], "WDX4 only"), ("only_WDX10", mm.TOOL_COL["WDX10"], "WDX10 only"), ("neither", "white", "neither")]
for k, setting in enumerate(SETTINGS):
    x = ag[ag.setting == setting].iloc[0]; left = 0; tot = sum(x[c] for c, _, _ in cols_)
    for c, col, _ in cols_:
        ax.barh(k, 100 * x[c] / tot, left=left, color=col, edgecolor="0.4", linewidth=0.5, height=0.62); left += 100 * x[c] / tot
    ax.text(101, k, f"{x.overlap_pct:.1f}", va="center", fontsize=8)
ax.text(101, -0.62, "overlap (%)", fontsize=7, color="0.3"); ax.set_yticks(range(3)); ax.set_yticklabels(["published\nsetting", "IVT\nread-off, 99%", "IVT normalisation,\n99%"], fontsize=8); ax.invert_yaxis()
ax.set_xlim(0, 112); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xlabel("All reads of FC1 and FC4 (%)"); ax.grid(axis="y", visible=False)
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=c, ec="0.4", lw=0.5) for _, c, _ in cols_], labels=[l for _, _, l in cols_], ncol=4, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.45, -0.2), columnspacing=0.9, handlelength=1.2)
ax.set_title("Reads assigned by WDX4 and WDX10", loc="left"); mm.panel_letter(ax, "B", dx=-0.3)
GROUPS = [("WDX4", "published"), ("WDX4", "abundance-corrected"), ("WDX10", "published"), ("WDX10", "abundance-corrected"), ("SeqTagger", "published")]
for k, (metric, ylab, ylim, letter) in enumerate((("recovery", "Correctly assigned reads\n(% of the sample's ground-truth reads)", (72, 98), "C"), ("precision", "In-panel precision (%)", (97.0, 100.1), "D"))):
    ax = fig.add_subplot(gs[1, 6 * k:6 * k + 6]); wbar = 0.16
    for gi, (model, setting) in enumerate(GROUPS):
        for si, sp in enumerate(mm.SPECIES):
            g = r[(r.model == model) & (r.setting == setting) & (r["sample"] == sp)]; xx = si + (gi - 2) * wbar
            ax.plot([xx - 0.055, xx + 0.055], [g[metric].mean()] * 2, color="black", lw=1.4, zorder=5)
            for _, x in g.iterrows():
                ax.scatter(xx, x[metric], marker=mm.RUN_MARK[x.run - 1], s=34, facecolor=mm.TOOL_COL[model] if setting == "published" else "white", edgecolor=mm.TOOL_COL[model], linewidth=1.1, zorder=4)
    for vline in (0.5, 1.5, 2.5): ax.axvline(vline, color="0.85", lw=0.6, ls=":")
    if metric == "precision": ax.axhline(99, color=mm.REF_GREY, ls=":", lw=1.2)
    ax.set_xticks(range(4)); ax.set_xticklabels([mm.SPECIES_COMMON[s].capitalize() for s in mm.SPECIES]); ax.set_ylim(*ylim); ax.set_ylabel(ylab); ax.grid(axis="x", visible=False); ax.set_xlim(-0.5, 3.5)
    ax.set_title("Correctly assigned reads per sample" if k == 0 else "Precision per sample", loc="left"); mm.panel_letter(ax, letter, dx=-0.15)
h = [Line2D([], [], marker="o", ls="", markersize=6.5, mfc=mm.TOOL_COL[m] if s_ == "published" else "white", mec=mm.TOOL_COL[m], mew=1.1) for m, s_ in GROUPS]
fig.legend(handles=h + [Line2D([], [], marker="o", ls="", mfc="0.6", mec="0.3", markersize=5.5), Line2D([], [], marker="^", ls="", mfc="0.6", mec="0.3", markersize=5.5), Line2D([], [], color="black", lw=1.4)],
           labels=[f"{m}, {'published' if s_ == 'published' else 'IVT normalisation 99%'}" for m, s_ in GROUPS] + ["run 1", "run 2", "mean of the two runs"], ncol=4, fontsize=7.5, loc="lower center", bbox_to_anchor=(0.53, 0.0), columnspacing=1.2)
mm.save(fig, "Fig6_yield_recovery")

v = {}
for _, x in y.iterrows():
    k = f"{x.model}_{x.fc}_{x.setting.replace('-', '_').replace(' ', '_')}"
    for c in ("assigned_all_reads", "assigned_pct_of_all", "gain_vs_published_pct", "run_precision", "run_retention"): v[f"{k}_{c}"] = float(x[c])
for model in mm.MODELS:
    for s in SETTINGS + ["no cutoff"]:
        g = y[(y.model == model) & (y.setting == s)]; k = f"{model}_{s.replace('-', '_').replace(' ', '_')}"
        v[f"{k}_assigned_total"] = float(g.assigned_all_reads.sum()); v[f"{k}_gain_min"] = float(g.gain_vs_published_pct.min()); v[f"{k}_gain_max"] = float(g.gain_vs_published_pct.max())
        v[f"{k}_run_precision_min"] = float(g.run_precision.min()); v[f"{k}_run_precision_max"] = float(g.run_precision.max())
for _, x in ag.iterrows():
    for c in ("both", "only_WDX4", "only_WDX10", "neither", "overlap_pct", "same_barcode_pct_of_both"): v[f"agree_{x.setting.replace('-', '_')}_{c}"] = float(x[c])
for _, x in r.iterrows():
    for c in ("recovery", "precision", "retention"): v[f"rec_{x.model}_{x.fc}_{x.setting.replace('-', '_').replace(' ', '_')}_{x['sample']}_{c}"] = float(x[c])
for (model, s, sp), g in r.groupby(["model", "setting", "sample"]):
    for c in ("recovery", "precision"): v[f"rec_{model}_{s.replace('-', '_').replace(' ', '_')}_{sp}_{c}_mean"] = float(g[c].mean())
for (model, s), g in r.groupby(["model", "setting"]):
    for c in ("recovery", "precision"):
        kk = s.replace('-', '_').replace(' ', '_'); v[f"rec_{model}_{kk}_{c}_min"] = float(g[c].min()); v[f"rec_{model}_{kk}_{c}_max"] = float(g[c].max())
        m_ = g.groupby("sample")[c].mean(); v[f"rec_{model}_{kk}_{c}_species_mean_min"] = float(m_.min()); v[f"rec_{model}_{kk}_{c}_species_mean_max"] = float(m_.max())
mm.register("yield", v, "f07_yield.py")
pd.set_option("display.width", 250)
print("draft of the 28th: WDX10 default 1,332,209 / 4,252,227; cis 1,474,131 / 4,623,030. WDX4 default 1,507,671 / 4,676,173. SeqTagger default 4,133,925 / 4,370,382; calibrated 4,215,926 / 4,429,971")
print(y[["model", "fc", "setting", "cutoffs", "assigned_all_reads", "gain_vs_published_pct", "run_precision", "run_retention"]].round(3).to_string(index=False))
print("draft of the 28th overlap: default 89.37 (both 5,553,968); cis 94.69 (both 5,915,368)"); print(ag.round(2).to_string(index=False))
