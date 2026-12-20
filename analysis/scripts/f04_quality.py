"""Supplementary Figure 4. Read quality, poly(A) tail estimation and demultiplexing at the published settings."""
import numpy as np, pandas as pd
import mm_common as mm
plt = mm.style()
from matplotlib.lines import Line2D
d = mm.load(["fc", "scope", "exp", "ref", "qs", "pa_len", "pa_status", "st_call", "st_q", "w4_def", "w10_def"], ref_only=True)
BINS = [-np.inf, 10, 15, 20, 25, np.inf]; LAB = ["<10", "10–<15", "15–<20", "20–<25", "≥25"]
d["qbin"] = pd.cut(d.qs, BINS, labels=LAB, right=False)
pa = np.where(d.pa_len.fillna(0) <= 0, "0", np.where(d.pa_len <= 100, "1–100", "101+")); d["pabin"] = pd.Categorical(pa, ["0", "1–100", "101+"])
st = np.where((d.st_call >= 0) & (d.st_q >= 50), d.st_call, np.where((d.st_call == -2) & (d.st_q >= 50), -2, -1))
call = {"SeqTagger": st, "WDX4": d.w4_def.to_numpy(), "WDX10": d.w10_def.to_numpy()}
exp = d.exp.to_numpy()
def metrics(by):
    rows = []
    for model in mm.MODELS:
        c = call[model]
        for ri, fc in enumerate(mm.RUNS[model]):
            m = (d.fc == fc).to_numpy()
            x = pd.DataFrame({"scope": d.scope[m].astype(str).to_numpy(), "bin": d[by][m].to_numpy(), "inp": (c[m] >= 0), "cor": (c[m] == exp[m])})
            g = x.groupby(["scope", "bin"], observed=True).agg(n=("inp", "size"), inp=("inp", "sum"), cor=("cor", "sum")).reset_index()
            g["model"] = model; g["fc"] = fc; g["run"] = ri + 1
            rows.append(g)
    t = pd.concat(rows); t["retention"] = np.where(t.n >= 100, 100 * t.inp / t.n, np.nan); t["precision"] = np.where(t.inp >= 100, 100 * t.cor / t.inp.clip(lower=1), np.nan)
    return t
q = metrics("qbin"); q["share_of_reads"] = 100 * q.n / q.groupby(["model", "fc", "scope"]).n.transform("sum"); mm.write_table(q, "T40_quality_bins")
p = metrics("pabin"); p["share_of_reads"] = 100 * p.n / p.groupby(["model", "fc", "scope"]).n.transform("sum"); mm.write_table(p, "T41_polyA_bins")
# poly(A) call rate per barcode
rows = []
for fc in mm.FCS:
    for scope in ("species", "IVT"):
        for i in range(4):
            x = d[(d.fc == fc) & (d.scope == scope) & (d.exp == i)]
            rows.append(dict(fc=fc, scope=scope, panel_index=i, barcode=mm.PANEL_LABELS[mm.TOOL_OF_FC[fc]][i], sample=mm.SPECIES_AT[fc][i], n=len(x), tail_called_pct=100 * (x.pa_len.fillna(0) > 0).mean()))
pr = pd.DataFrame(rows); mm.write_table(pr, "T42_polyA_call_rate")

def draw(t, order, xlabel, axes, letters=("A", "B"), ylims=((48, 100), (91, 100.3)), legend=True):
    for r_, (metric, ylab) in enumerate((("retention", "In-panel retention (%)"), ("precision", "In-panel precision (%)"))):
        for c_, model in enumerate(["SeqTagger", "WDX4", "WDX10"]):
            ax = axes[r_][c_]
            for ri, fc in enumerate(mm.RUNS[model]):
                for scope in ("species", "IVT"):
                    g = t[(t.model == model) & (t.fc == fc) & (t.scope == scope)].set_index("bin").reindex(order)
                    ax.plot(range(len(order)), g[metric], color=mm.FC_COL[fc], ls="-" if scope == "species" else "--", lw=1.6, marker=mm.RUN_MARK[ri], markersize=5.5,
                            markerfacecolor=mm.FC_COL[fc] if scope == "species" else "white", markeredgecolor=mm.FC_COL[fc])
            ax.set_ylim(*ylims[r_]); ax.set_xticks(range(len(order))); ax.set_xticklabels(order if r_ == 1 else [])
            if r_ == 0: ax.set_title(model)
            if c_ == 0: ax.set_ylabel(ylab); mm.panel_letter(ax, letters[r_], dx=-0.2)
            if r_ == 1 and c_ == 1: ax.set_xlabel(xlabel)
    if legend:
        h = [Line2D([], [], color="0.3", lw=1.6, marker="o", markerfacecolor="0.3", label="species reads"), Line2D([], [], color="0.3", lw=1.6, ls="--", marker="o", markerfacecolor="white", label="IVT reads")]
        h += [Line2D([], [], color=mm.FC_COL[f], lw=2.5, label=f) for f in ("FC2", "FC3", "FC1", "FC4")]
        axes[0][2].legend(handles=h, ncol=2, fontsize=7, loc="lower right")

fig = plt.figure(figsize=(11.2, 16.0))
outer = fig.add_gridspec(3, 1, height_ratios=[2.0, 1.05, 2.0], hspace=0.32, left=0.07, right=0.985, top=0.97, bottom=0.045)
g1 = outer[0].subgridspec(2, 3, hspace=0.12, wspace=0.2); g2 = outer[1].subgridspec(1, 2, wspace=0.22, width_ratios=[1.1, 1]); g3 = outer[2].subgridspec(2, 3, hspace=0.12, wspace=0.2)
axes1 = [[fig.add_subplot(g1[r, c]) for c in range(3)] for r in range(2)]; axes3 = [[fig.add_subplot(g3[r, c]) for c in range(3)] for r in range(2)]
draw(q, LAB, "Mean read quality score", axes1)
draw(p, ["0", "1–100", "101+"], "Estimated poly(A) tail length (nt)", axes3, letters=("E", "F"), ylims=((70, 100), (97, 100.2)), legend=False)

# C, D: quality bin occupancy and poly(A) call rate
ax = fig.add_subplot(g2[0, 0])
for ri, fc in enumerate(mm.FCS):
    for scope in ("species", "IVT"):
        g = q[(q.fc == fc) & (q.scope == scope)].drop_duplicates(["bin"]).set_index("bin").reindex(LAB)
        ax.plot(range(5), g.share_of_reads, color=mm.FC_COL[fc], ls="-" if scope == "species" else "--", lw=1.5, marker="o", markersize=4.5, markerfacecolor=mm.FC_COL[fc] if scope == "species" else "white")
ax.set_xticks(range(5)); ax.set_xticklabels(LAB); ax.set_xlabel("Mean read quality score"); ax.set_ylabel("Ground-truth reads (%)"); ax.set_title("Quality of ground-truth reads", loc="left"); mm.panel_letter(ax, "C", dx=-0.13)
h = [Line2D([], [], color=mm.FC_COL[f], lw=2.5, label=f) for f in mm.FCS] + [Line2D([], [], color="0.3", lw=1.5, label="species"), Line2D([], [], color="0.3", lw=1.5, ls="--", label="IVT")]
ax.legend(handles=h, ncol=2, fontsize=7.5, loc="upper left")
ax = fig.add_subplot(g2[0, 1])
for _, x in pr.iterrows():
    yy = x.panel_index + (0.18 if x.scope == "species" else -0.18); xo = mm.FCS.index(x.fc)
    ax.scatter(x.tail_called_pct, yy + (xo - 1.5) * 0.06, color=mm.FC_COL[x.fc], marker="o" if x.scope == "species" else "s", s=34,
               facecolor=mm.FC_COL[x.fc] if x.scope == "species" else "white", zorder=3)
ax.set_yticks(range(4)); ax.set_yticklabels([f"{a} / {b}" for a, b in zip(mm.PANEL_LABELS["WarpDemuX"], mm.PANEL_LABELS["SeqTagger"])]); ax.invert_yaxis()
ax.set_xlabel("Reads with an estimated poly(A) tail (%)"); ax.set_xlim(0, 100); ax.set_title("Poly(A) tail estimation by barcode", loc="left"); mm.panel_letter(ax, "D", dx=-0.2)
ax.legend(handles=[Line2D([], [], marker="o", ls="", color="0.3", label="species"), Line2D([], [], marker="s", ls="", color="0.3", markerfacecolor="white", label="IVT")], fontsize=7.5, loc="lower right")
mm.save(fig, "FigS4_quality_polyA")

v = {}
for _, x in q.iterrows():
    for c in ("retention", "precision", "share_of_reads"):
        v[f"{x.model}_{x.scope}_{x.fc}_q{LAB.index(x['bin'])}_{c}"] = None if pd.isna(x[c]) else float(x[c])
for model in mm.MODELS:
    for scope in ("species", "IVT"):
        for bi in range(5):
            g = q[(q.model == model) & (q.scope == scope) & (q["bin"] == LAB[bi])]
            for c in ("retention", "precision"):
                v[f"{model}_{scope}_q{bi}_{c}_min"] = float(g[c].min()); v[f"{model}_{scope}_q{bi}_{c}_max"] = float(g[c].max())
sh = q.drop_duplicates(["fc", "scope", "bin"])
for scope in ("species", "IVT"):
    for bi in range(5):
        g = sh[(sh.scope == scope) & (sh["bin"] == LAB[bi])]; v[f"share_{scope}_q{bi}_min"] = float(g.share_of_reads.min()); v[f"share_{scope}_q{bi}_max"] = float(g.share_of_reads.max())
for _, x in p.iterrows():
    for c in ("retention", "precision", "share_of_reads"):
        v[f"pa_{x.model}_{x.scope}_{x.fc}_{['0','1–100','101+'].index(x['bin'])}_{c}"] = None if pd.isna(x[c]) else float(x[c])
for _, x in pr.iterrows(): v[f"pa_called_{x.fc}_{x.scope}_bc{x.panel_index}"] = float(x.tail_called_pct)
for i in range(4):
    for tool, fcs in (("WDX", ["FC1", "FC4"]), ("ST", ["FC2", "FC3"])):
        g = pr[(pr.panel_index == i) & pr.fc.isin(fcs)]; v[f"pa_called_{tool}_bc{i}_min"] = float(g.tail_called_pct.min()); v[f"pa_called_{tool}_bc{i}_max"] = float(g.tail_called_pct.max())
mm.register("quality", v, "f04_quality.py")
pd.set_option("display.width", 250)
print(q[q.scope == "species"].pivot_table(index=["model", "fc"], columns="bin", values=["retention", "precision"], observed=True).round(1).to_string())
print(pr.pivot_table(index=["panel_index"], columns=["fc", "scope"], values="tail_called_pct").round(1).to_string())
