"""Figure 2. Performance at the published settings (WarpDemuX original 99% thresholds; SeqTagger baseQ >= 50)."""
import numpy as np, pandas as pd
import mm_common as mm
plt = mm.style()
from matplotlib.lines import Line2D
cubes = mm.load_cubes(); H = cubes["H"]
frac = pd.read_csv(mm.TAB + "/T01_default_fractions.tsv", sep="\t")
rows = []
for model in mm.MODELS:
    for ri, fc in enumerate(mm.RUNS[model]):
        for scope in ("species", "IVT"):
            t = H[(model, fc, scope, "default")]
            for i in range(4):
                sp = mm.SPECIES_AT[fc][i]
                rows.append(dict(model=model, fc=fc, run=ri + 1, scope=scope, panel_index=i, barcode=mm.PANEL_LABELS[mm.TOOL_OF_FC[fc]][i], sample=sp,
                                 n_origin=int(t[i].sum()), retention=100 * t[i, :4].sum() / t[i].sum(), correct_of_origin=100 * t[i, i] / t[i].sum(),
                                 calls_to_barcode=int(t[:, i].sum()), precision=100 * t[i, i] / t[:, i].sum(),
                                 off_panel=100 * t[i, 4] / t[i].sum(), not_assigned=100 * t[i, 5] / t[i].sum()))
pb = pd.DataFrame(rows); mm.write_table(pb, "T20_default_per_barcode")

fig = plt.figure(figsize=(11.2, 8.4))
gs = fig.add_gridspec(2, 2, height_ratios=[0.9, 1.25], width_ratios=[1.55, 1], hspace=0.38, wspace=0.18, left=0.07, right=0.985, top=0.95, bottom=0.07)
# ---- A
sub = gs[0, 0].subgridspec(2, 3, wspace=0.10, hspace=0.18)
cats = ["in_panel", "off_panel", "not_assigned"]; lab = ["In-panel", "Off-panel", "Not assigned"]
for r_, scope in enumerate(("IVT", "species")):
    for c_, model in enumerate(["SeqTagger", "WDX4", "WDX10"]):
        ax = fig.add_subplot(sub[r_, c_]); y0 = np.arange(3)[::-1]
        for ri, fc in enumerate(mm.RUNS[model]):
            x = frac[(frac.model == model) & (frac.fc == fc) & (frac.scope == scope)].iloc[0]
            v = [x[c] for c in cats]
            ax.barh(y0 + (0.5 - ri) * 0.36, v, height=0.34, color=mm.FC_COL[fc])
            for yy, vv in zip(y0 + (0.5 - ri) * 0.36, v):
                ax.text(vv + 1.5, yy, mm.hu(vv, 1), va="center", fontsize=7)
        ax.set_xlim(0, 118); ax.set_yticks(y0); ax.set_yticklabels(lab if c_ == 0 else []); ax.grid(axis="y", visible=False)
        ax.set_xticks([0, 50, 100]); ax.tick_params(axis="y", length=0)
        if r_ == 0: ax.set_title(model, fontsize=9.5); ax.set_xticklabels([])
        if c_ == 0: ax.set_ylabel("IVT" if scope == "IVT" else "Species", fontsize=9, fontweight="bold")
        if r_ == 1 and c_ == 1: ax.set_xlabel("Reference reads (%)")
        if r_ == 0 and c_ == 0: mm.panel_letter(ax, "A", dx=-0.62, dy=1.12)
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=mm.FC_COL[f]) for f in mm.FCS], labels=mm.FCS, ncol=4, loc="upper left", bbox_to_anchor=(0.36, 1.005),
           handlelength=1.0, columnspacing=1.0, fontsize=8)
# ---- B definitions
ax = fig.add_subplot(gs[0, 1]); ax.set_axis_off(); ax.grid(False); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
mm.panel_letter(ax, "B", dx=0.0, dy=1.0)
def frac_box(y, name, num, den):
    ax.text(0.5, y + 0.19, name, ha="center", va="center", fontsize=9.5, fontweight="bold")
    ax.text(0.5, y + 0.075, num, ha="center", va="center", fontsize=8.5)
    ax.plot([0.12, 0.88], [y + 0.01, y + 0.01], color="0.2", lw=0.9)
    ax.text(0.5, y - 0.06, den, ha="center", va="center", fontsize=8.5)
frac_box(0.62, "In-panel retention of a sample (%)", "its reference reads assigned to any loaded barcode", "all its reference reads")
frac_box(0.14, "In-panel precision of a barcode (%)", "reads assigned to it that come from its own sample", "all reference reads assigned to it")
# ---- C, D
mk = {1: "o", 2: "^"}
for k, (metric, ylab, ylim, letter) in enumerate((("retention", "In-panel retention (%)", (70, 100), "C"), ("precision", "In-panel precision (%)", (96.8, 100.15), "D"))):
    sub = gs[1, k].subgridspec(3, 1, hspace=0.16)
    for r_, model in enumerate(["SeqTagger", "WDX4", "WDX10"]):
        ax = fig.add_subplot(sub[r_, 0]); g = pb[(pb.model == model) & (pb.scope == "species")]
        for _, x in g.iterrows():
            xi = mm.SPECIES.index(x["sample"]) + (-0.16 if x.run == 1 else 0.16)
            ax.scatter(xi, x[metric], marker=mk[x.run], s=46, color=mm.BC_COL[x.panel_index], edgecolor="white", linewidth=0.5, zorder=3)
            ax.text(xi, x[metric] + (ylim[1] - ylim[0]) * 0.055, mm.hu(x[metric], 2) if metric == "precision" else mm.hu(x[metric], 1), ha="center", va="bottom", fontsize=6.6 if metric == "precision" else 7)
        ax.set_ylim(*ylim); ax.set_xlim(-0.5, 3.5); ax.set_xticks(range(4)); ax.grid(axis="x", visible=False)
        for v in (0.5, 1.5, 2.5): ax.axvline(v, color="0.85", lw=0.6, ls=":")
        ax.set_xticklabels([mm.SPECIES_COMMON[s].capitalize() for s in mm.SPECIES] if r_ == 2 else [])
        ax.set_ylabel(model, fontsize=9, fontweight="bold")
        ax.set_ylim(ylim[0], ylim[1] + (ylim[1] - ylim[0]) * 0.12)
        if r_ == 0:
            mm.panel_letter(ax, letter, dx=-0.10 if k == 0 else -0.16, dy=1.10); ax.set_title(ylab, loc="left", fontsize=9.5)
h = [Line2D([], [], marker="s", ls="", color=mm.BC_COL[i], markersize=7, label=f"{mm.PANEL_LABELS['WarpDemuX'][i]} / {mm.PANEL_LABELS['SeqTagger'][i]}") for i in range(4)]
h += [Line2D([], [], marker="o", ls="", color="0.3", markersize=6, label="run 1"), Line2D([], [], marker="^", ls="", color="0.3", markersize=6, label="run 2")]
fig.legend(handles=h, ncol=6, loc="lower center", bbox_to_anchor=(0.53, 0.0), fontsize=8, columnspacing=1.2, handletextpad=0.3)
mm.save(fig, "Fig2_published_settings")

# ---- numbers
v = {}
for model in mm.MODELS:
    for scope in ("species", "IVT"):
        f = frac[(frac.model == model) & (frac.scope == scope)]
        for c in ("in_panel", "off_panel", "not_assigned", "in_panel_precision"):
            v[f"{model}_{scope}_{c}_min"] = float(f[c].min()); v[f"{model}_{scope}_{c}_max"] = float(f[c].max())
            for _, x in f.iterrows(): v[f"{model}_{scope}_{c}_{x.fc}"] = float(x[c])
    g = pb[(pb.model == model) & (pb.scope == "species")]
    v[f"{model}_ret_min"] = float(g.retention.min()); v[f"{model}_ret_max"] = float(g.retention.max())
    v[f"{model}_prec_min"] = float(g.precision.min()); v[f"{model}_prec_max"] = float(g.precision.max())
    for _, x in g.iterrows():
        v[f"{model}_ret_{x.fc}_{x['sample']}"] = float(x.retention); v[f"{model}_prec_{x.fc}_{x['sample']}"] = float(x.precision)
    for sp in mm.SPECIES:
        v[f"{model}_prec_{sp}_mean"] = float(g[g["sample"] == sp].precision.mean()); v[f"{model}_ret_{sp}_mean"] = float(g[g["sample"] == sp].retention.mean())
    for i in range(4):
        v[f"{model}_ret_bc{i}_min"] = float(g[g.panel_index == i].retention.min()); v[f"{model}_ret_bc{i}_max"] = float(g[g.panel_index == i].retention.max())
mm.register("default", v, "f02_defaults.py")
pd.set_option("display.width", 220)
print(pb[pb.scope == "species"][["model", "fc", "barcode", "sample", "retention", "precision", "not_assigned", "off_panel"]].round(2).to_string(index=False))
