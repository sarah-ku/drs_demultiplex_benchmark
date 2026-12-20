"""Figure 3. Where misassigned reads go: loaded barcodes (silent) or unused barcodes (visible)."""
import numpy as np, pandas as pd
import mm_common as mm
plt = mm.style()
from matplotlib.lines import Line2D
cubes = mm.load_cubes(); H, N = cubes["H"], cubes["N"]
UNUSED = {"WDX4": 0, "WDX10": 6, "SeqTagger": 92}

def allocation(model, fc, scope, setting):
    """Shares of reference reads: correct, in-panel incorrect, off-panel, not assigned."""
    n = N[(fc, scope)].sum()
    if setting == "published":
        t = H[(model, fc, scope, "default")]; cor = np.trace(t[:, :4]); inp = t[:, :4].sum(); off = t[:, 4].sum()
    else:
        c = H[(model, fc, scope)].sum(-1); cor = np.trace(c[:, :4]); inp = c[:, :4].sum(); off = c[:, 4].sum()
    return dict(correct=100 * cor / n, in_panel_incorrect=100 * (inp - cor) / n, off_panel=100 * off / n, not_assigned=100 * (n - inp - off) / n,
                n=int(n), n_correct=int(cor), n_in_panel_incorrect=int(inp - cor), n_off_panel=int(off))
rows = []
for model in mm.MODELS:
    for fc in mm.RUNS[model]:
        for scope in ("species", "IVT"):
            for setting in ("no cutoff", "published"):
                a = allocation(model, fc, scope, setting)
                a.update(model=model, fc=fc, scope=scope, setting=setting)
                assigned = a["n_correct"] + a["n_in_panel_incorrect"] + a["n_off_panel"]
                a["in_panel_precision"] = 100 * a["n_correct"] / (a["n_correct"] + a["n_in_panel_incorrect"])
                a["precision_all_classes"] = 100 * a["n_correct"] / assigned            # every class counted: what a full-plex library would see
                a["off_panel_share_of_calls"] = 100 * a["n_off_panel"] / assigned
                a["wrong_per_loaded_alternative"] = 100 * a["n_in_panel_incorrect"] / a["n"] / 3
                a["off_per_unused_class"] = 100 * a["n_off_panel"] / a["n"] / UNUSED[model] if UNUSED[model] else np.nan
                a["share_of_errors_visible"] = 100 * a["n_off_panel"] / max(a["n_off_panel"] + a["n_in_panel_incorrect"], 1)
                rows.append(a)
al = pd.DataFrame(rows); mm.write_table(al, "T30_allocation")
eq = al.groupby(["model", "scope", "setting"], sort=False).mean(numeric_only=True).reset_index()

# ---- SeqTagger sweep of baseQ
sw = []
for fc in mm.RUNS["SeqTagger"]:
    for scope in ("species", "IVT"):
        c = mm.suf(H[("SeqTagger", fc, scope)]); n = N[(fc, scope)].sum()
        for q in range(340, 801, 5):
            cor = sum(c[i, i, q] for i in range(4)); inp = c[:, :4, q].sum(); off = c[:, 4, q].sum()
            sw.append(dict(fc=fc, scope=scope, baseQ=q / 10, in_panel_retention=100 * inp / n, off_panel_share_of_calls=100 * off / (inp + off),
                           off_panel_reads=int(off), in_panel_precision=100 * cor / inp, precision_all_classes=100 * cor / (inp + off)))
sw = pd.DataFrame(sw); mm.write_table(sw, "T31_seqtagger_baseq_sweep")

# ---- identity of off-panel barcodes (species reference reads)
d = mm.load(["fc", "scope", "origin", "exp", "ref", "st_idx", "st_q", "st_call", "w10_ship"], ref_only=True)
s = d[(d.scope == "species") & d.fc.isin(["FC2", "FC3"]) & (d.st_call == -2)]
ident, totals = {}, {}
nsp = d[(d.scope == "species") & d.fc.isin(["FC2", "FC3"])].groupby(["fc", "origin"], observed=True).size()
for cut in (0, 40, 50, 60):
    x = s[s.st_q >= cut]; totals[cut] = int(len(x))
    rate = (x.groupby(["fc", "origin", "st_idx"], observed=True).size() / nsp).rename("rate").reset_index()
    full = pd.MultiIndex.from_product([["FC2", "FC3"], mm.SPECIES, [i for i in range(1, 97) if i not in mm.ST_BC]], names=["fc", "origin", "st_idx"])
    rate = rate.set_index(["fc", "origin", "st_idx"]).reindex(full, fill_value=0).reset_index()
    per_run = rate.groupby(["fc", "st_idx"]).rate.mean().unstack(0)                 # species weighted equally within a run
    share = 100 * per_run / per_run.sum(); share["both"] = 100 * per_run.mean(axis=1) / per_run.mean(axis=1).sum()
    ident[cut] = share.sort_values("both", ascending=False)
    t = ident[cut].reset_index(); t["baseQ_cutoff"] = cut; t["rank"] = np.arange(1, len(t) + 1)
    ident[cut] = t
idt = pd.concat(ident.values()); mm.write_table(idt, "T32_seqtagger_offpanel_identity")
w = d[(d.scope == "species") & d.fc.isin(["FC1", "FC4"]) & d.w10_ship.isin([6, 8, 9, 10, 11, 12])]
wt = w.groupby(["fc", "w10_ship"], observed=True).size().unstack(0); mm.write_table(wt.reset_index(), "T33_wdx10_offpanel_identity")
del d

fig = plt.figure(figsize=(11.2, 8.2))
gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.26, left=0.085, right=0.985, top=0.94, bottom=0.08, width_ratios=[1.15, 1])
# ---- A allocation
ax = fig.add_subplot(gs[0, 0]); cats = ["correct", "in_panel_incorrect", "off_panel", "not_assigned"]
names = ["Correct (in the colour of the model)", "Loaded barcode, incorrect", "Unused barcode (off-panel)", "Not assigned"]
shade = {"correct": 1.0, "in_panel_incorrect": 1.0, "off_panel": 1.0, "not_assigned": 1.0}
ccol = {"correct": "0.80", "in_panel_incorrect": "#B2182B", "off_panel": "#F4A582", "not_assigned": "white"}
yl, y = [], 0
for model in ["SeqTagger", "WDX10", "WDX4"]:
    for setting in ("no cutoff", "published"):
        x = eq[(eq.model == model) & (eq.scope == "species") & (eq.setting == setting)].iloc[0]; left = 0
        for c in cats:
            ax.barh(y, x[c], left=left, color=mm.TOOL_COL[model] if c == "correct" else ccol[c], edgecolor="0.4", linewidth=0.4, height=0.72,
                    alpha=0.9 if c == "correct" else 1)
            left += x[c]
        ax.text(101, y, f"{mm.hu(x['in_panel_incorrect'], 2)} / {mm.hu(x['off_panel'], 2)}", va="center", fontsize=7.5)
        yl.append(f"{model}, {'published setting' if setting == 'published' else setting}"); y += 1
    y += 0.35
pos = [0, 1, 2.35, 3.35, 4.7, 5.7]
ax.set_yticks(pos); ax.set_yticklabels(yl); ax.invert_yaxis(); ax.set_xlim(0, 118); ax.set_xticks([0, 25, 50, 75, 100]); ax.grid(axis="y", visible=False)
ax.set_xlabel("Species reference reads (%)"); ax.set_title("Fate of species reads", loc="left")
ax.text(101, -0.75, "incorrect / off-panel (%)", fontsize=7, color="0.3")
h = [plt.Rectangle((0, 0), 1, 1, fc="0.6", ec="0.4", lw=0.4), plt.Rectangle((0, 0), 1, 1, fc=ccol["in_panel_incorrect"], ec="0.4", lw=0.4),
     plt.Rectangle((0, 0), 1, 1, fc=ccol["off_panel"], ec="0.4", lw=0.4), plt.Rectangle((0, 0), 1, 1, fc="white", ec="0.4", lw=0.4)]
ax.legend(h, names, ncol=2, loc="upper center", bbox_to_anchor=(0.36, -0.17), fontsize=7.5, columnspacing=1.0); mm.panel_letter(ax, "A", dx=-0.42)
# ---- B rate per class
ax = fig.add_subplot(gs[0, 1]); xs = []; k = 0
for model in ["SeqTagger", "WDX10", "WDX4"]:
    for setting, off in (("no cutoff", -0.2), ("published", 0.2)):
        g = al[(al.model == model) & (al.scope == "species") & (al.setting == setting)]
        for ri, (_, x) in enumerate(g.iterrows()):
            ax.scatter(k + off - 0.06, x.wrong_per_loaded_alternative, marker=mm.RUN_MARK[ri], s=42, color="#B2182B", edgecolor="white", linewidth=0.5, zorder=3)
            if UNUSED[model]:
                ax.scatter(k + off + 0.06, x.off_per_unused_class, marker=mm.RUN_MARK[ri], s=42, color="#F4A582", edgecolor="0.3", linewidth=0.5, zorder=3)
    k += 1
ax.set_yscale("log"); ax.set_xticks([-0.2, 0.2, 0.8, 1.2, 1.8, 2.2]); ax.set_xticklabels(["no\ncutoff", "published", "no\ncutoff", "published", "no\ncutoff", "published"], fontsize=7.5)
for i, m in enumerate(["SeqTagger", "WDX10", "WDX4"]): ax.text(i, 1.03, m, transform=ax.get_xaxis_transform(), ha="center", fontsize=9, fontweight="bold")
ax.set_ylabel("Species reads misassigned per barcode (%)"); ax.grid(axis="x", visible=False); ax.set_xlim(-0.55, 2.55)
ax.legend([Line2D([], [], marker="o", ls="", color="#B2182B", markersize=6), Line2D([], [], marker="o", ls="", color="#F4A582", markeredgecolor="0.3", markersize=6)],
          ["per other loaded barcode (3)", "per unused barcode (92 or 6)"], loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=7.5)
ax.set_title("Misassigned reads per barcode", loc="left", pad=16); mm.panel_letter(ax, "B", dx=-0.17, dy=1.10)
# ---- C sweep
ax = fig.add_subplot(gs[1, 0])
for ri, fc in enumerate(mm.RUNS["SeqTagger"]):
    g = sw[(sw.fc == fc) & (sw.scope == "species")]
    ax.plot(g.baseQ, g.off_panel_share_of_calls, color=mm.FC_COL[fc], ls=mm.RUN_LS[ri], lw=1.8, label=f"{fc}, off-panel share of assigned reads")
ax.set_yscale("log"); ax.set_ylabel("Off-panel share of assigned reads (%)"); ax.set_xlabel("baseQ cutoff (≥ x)")
ax.axvline(50, color=mm.REF_GREY, ls=":", lw=1.2); ax.text(50.6, ax.get_ylim()[1] * 0.55, "recommended", fontsize=7.5, color=mm.REF_GREY)
ax2 = ax.twinx(); ax2.grid(False)
for ri, fc in enumerate(mm.RUNS["SeqTagger"]):
    g = sw[(sw.fc == fc) & (sw.scope == "species")]
    ax2.plot(g.baseQ, g.in_panel_retention, color="0.45", ls=mm.RUN_LS[ri], lw=1.2)
ax2.set_ylabel("In-panel retention (%)", color="0.35"); ax2.set_ylim(0, 100); ax2.spines["right"].set_visible(True); ax2.tick_params(axis="y", colors="0.35")
ax.legend([Line2D([], [], color=mm.FC_COL["FC2"], lw=1.8), Line2D([], [], color=mm.FC_COL["FC3"], lw=1.8, ls="--"), Line2D([], [], color="0.45", lw=1.2)],
          ["FC2, off-panel share", "FC3, off-panel share", "in-panel retention (right axis)"], loc="lower left", fontsize=7.5)
ax.set_xlim(34, 80); ax.set_title("SeqTagger: effect of the baseQ cutoff", loc="left"); mm.panel_letter(ax, "C", dx=-0.15)
# ---- D identity
ax = fig.add_subplot(gs[1, 1]); cc = {0: "black", 40: "0.6", 50: mm.TOOL_COL["SeqTagger"], 60: "#74C476"}
for cut in (0, 40, 50, 60):
    t = ident[cut]; ax.plot(t["rank"], t["both"], color=cc[cut], lw=2.0 if cut == 50 else 1.3, ls=":" if cut == 0 else "-", label=(f"no cutoff  ({totals[cut]:,} reads)" if cut == 0 else f"baseQ ≥ {cut}  ({totals[cut]:,} reads)"))
t = ident[50].head(5)
for i, (_, x) in enumerate(t.iterrows()):
    ax.annotate(f"SCBC-{int(x.st_idx):02d}  ({mm.hu(x.both, 1)}%)", xy=(x["rank"], x.both), xytext=(30, 13.5 - i * 1.2), fontsize=7.5,
                arrowprops=dict(arrowstyle="-", color="0.4", lw=0.5), va="center")
ax.set_xlabel("Unused barcode, ranked"); ax.set_ylabel("Share of off-panel assignments (%)"); ax.legend(loc="upper right", fontsize=7.5, bbox_to_anchor=(1.0, 0.5))
ax.set_xlim(0, 93); ax.set_ylim(0, 17.5); ax.set_title("SeqTagger: reads per unused barcode", loc="left"); mm.panel_letter(ax, "D", dx=-0.17)
mm.save(fig, "Fig3_offpanel")

v = {}
for _, x in al.iterrows():
    key = f"{x.model}_{x.scope}_{'nofilter' if x.setting != 'published' else 'published'}_{x.fc}"
    for c in ("correct", "in_panel_incorrect", "off_panel", "not_assigned", "in_panel_precision", "precision_all_classes", "off_panel_share_of_calls",
              "wrong_per_loaded_alternative", "off_per_unused_class", "share_of_errors_visible"):
        v[f"{key}_{c}"] = float(x[c])
for _, x in eq.iterrows():
    key = f"{x.model}_{x.scope}_{'nofilter' if x.setting != 'published' else 'published'}_mean"
    for c in ("correct", "in_panel_incorrect", "off_panel", "not_assigned", "in_panel_precision", "precision_all_classes", "off_panel_share_of_calls",
              "wrong_per_loaded_alternative", "off_per_unused_class", "share_of_errors_visible"):
        v[f"{key}_{c}"] = float(x[c])
for cut in totals: v[f"seqt_offpanel_species_reads_baseq{cut}"] = totals[cut]
for cut in (0, 50):
    t = ident[cut]; v[f"seqt_offpanel_top5_share_baseq{cut}"] = float(t.both.head(5).sum()); v[f"seqt_offpanel_top10_share_baseq{cut}"] = float(t.both.head(10).sum())
    v[f"seqt_offpanel_top5_ids_baseq{cut}"] = ", ".join(f"SCBC-{int(i):02d}" for i in t.st_idx.head(5)); v[f"seqt_offpanel_top1_share_baseq{cut}"] = float(t.both.iloc[0])
    v[f"seqt_offpanel_n_barcodes_hit_baseq{cut}"] = int((t.both > 0).sum())
v["seqt_offpanel_rank_spearman_runs_baseq50"] = float(ident[50][["FC2", "FC3"]].corr(method="spearman").iloc[0, 1])
for fc in ("FC2", "FC3"):
    g = sw[(sw.fc == fc) & (sw.scope == "species")].set_index("baseQ")
    for q in (34.0, 40.0, 50.0, 60.0):
        for c in ("in_panel_retention", "off_panel_share_of_calls", "in_panel_precision", "precision_all_classes", "off_panel_reads"):
            v[f"seqt_{fc}_baseq{int(q)}_{c}"] = float(g.loc[q, c])
for fc in ("FC1", "FC4"): v[f"wdx10_offpanel_species_reads_default_{fc}"] = int(wt[fc].sum())
NCLASS = {"WDX4": 4, "WDX10": 10, "SeqTagger": 96}
for _, x in al[(al.scope == "species") & (al.setting == "published")].iterrows():
    k = NCLASS[x.model]; wrong = (k - 1) * x.wrong_per_loaded_alternative          # every other class attracts reads at the rate seen for loaded barcodes
    v[f"{x.model}_{x.fc}_full_set_precision_low"] = float(100 * x.correct / (x.correct + wrong)); v[f"{x.model}_{x.fc}_full_set_precision_high"] = float(x.precision_all_classes)
    v[f"{x.model}_{x.fc}_loaded_over_unused_rate_ratio"] = float(x.wrong_per_loaded_alternative / x.off_per_unused_class) if UNUSED[x.model] else None
for _, x in al[(al.scope == "species") & (al.setting == "no cutoff")].iterrows():
    v[f"{x.model}_{x.fc}_nocutoff_unused_over_loaded_rate_ratio"] = float(x.off_per_unused_class / x.wrong_per_loaded_alternative) if UNUSED[x.model] else None
for m in ("WDX10", "SeqTagger"):
    for key in ("full_set_precision_low", "full_set_precision_high", "loaded_over_unused_rate_ratio", "nocutoff_unused_over_loaded_rate_ratio"):
        vals = [v[f"{m}_{fc}_{key}"] for fc in mm.RUNS[m]]; v[f"{m}_{key}_min"] = min(vals); v[f"{m}_{key}_max"] = max(vals)
    e = al[(al.model == m) & (al.scope == "species") & (al.setting == "published")]; v[f"{m}_published_share_visible_min"] = float(e.share_of_errors_visible.min()); v[f"{m}_published_share_visible_max"] = float(e.share_of_errors_visible.max())
    e = al[(al.model == m) & (al.scope == "species") & (al.setting == "no cutoff")]; v[f"{m}_nocutoff_share_visible_min"] = float(e.share_of_errors_visible.min()); v[f"{m}_nocutoff_share_visible_max"] = float(e.share_of_errors_visible.max())
mm.register("offpanel", v, "f03_offpanel.py")
print({k: round(x, 3) for k, x in v.items() if isinstance(x, float) and ("full_set" in k or "rate_ratio" in k or "share_visible" in k) and k.endswith(("min", "max"))})
pd.set_option("display.width", 250)
print(al[al.scope == "species"][["model", "fc", "setting", "correct", "in_panel_incorrect", "off_panel", "not_assigned", "in_panel_precision", "precision_all_classes", "wrong_per_loaded_alternative", "off_per_unused_class", "share_of_errors_visible"]].round(3).to_string(index=False))
print("off-panel species totals by baseQ cutoff (draft of the 28th: 73,206 / 12,252 / 2,215 at 40 / 50 / 60):", totals)
print(ident[50].head(6).round(2).to_string(index=False)); print(ident[0].head(6).round(2).to_string(index=False)); print(wt)
