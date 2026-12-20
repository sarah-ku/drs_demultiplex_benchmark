"""Supplementary Figure 4, "Demultiplexing by read quality and poly(A) tail estimate"."""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mm_common as mm; __import__("os").makedirs(mm.OUT, exist_ok=True)
def save_table(df, name): df.to_csv(os.path.join(mm.OUT, f"S4_{name}_80pct.tsv"), sep="\t", index=False, float_format="%.6g")   # as mm.write_table
plt = mm.style()
plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11})   # as S3: about 7 pt at print width
PRE21 = os.environ.get("QUAL_PRE21NOV") == "1"
NEW17 = (not PRE21) and os.environ.get("S4_PRE17DEC") != "1"   # the titles of A and D removed (header)
if not PRE21: plt.rcParams.update({"font.family": "Arial", "axes.titlesize": 14, "axes.labelsize": 13, "xtick.labelsize": 12.5, "ytick.labelsize": 12.5, "legend.fontsize": 12.5})
FS = (lambda old, new: old) if PRE21 else (lambda old, new: new)
def _letter(ax, letter, dx=-0.12, dy=1.06): ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left")
mm.panel_letter = _letter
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
q = metrics("qbin"); q["share_of_reads"] = 100 * q.n / q.groupby(["model", "fc", "scope"]).n.transform("sum"); save_table(q, "T40_quality_bins")
p = metrics("pabin"); p["share_of_reads"] = 100 * p.n / p.groupby(["model", "fc", "scope"]).n.transform("sum"); save_table(p, "T41_polyA_bins")
# poly(A) call rate per barcode
rows = []
for fc in mm.FCS:
    for scope in ("species", "IVT"):
        for i in range(4):
            x = d[(d.fc == fc) & (d.scope == scope) & (d.exp == i)]
            rows.append(dict(fc=fc, scope=scope, panel_index=i, barcode=mm.PANEL_LABELS[mm.TOOL_OF_FC[fc]][i], sample=mm.SPECIES_AT[fc][i], n=len(x), tail_called_pct=100 * (x.pa_len.fillna(0) > 0).mean()))
pr = pd.DataFrame(rows); save_table(pr, "T42_polyA_call_rate")

def draw(t, order, xlabel, axes, letters=("A", "B"), ylims=((48, 100), (91, 100.3)), legend=True, rot=0):
    for r_, (metric, ylab) in enumerate((("retention", FS("In-panel retention (%)", "In-panel\nretention (%)")), ("precision", FS("In-panel precision (%)", "In-panel\nprecision (%)")))):   # two lines, so that the shorter rows' labels clear the letters below
        for c_, model in enumerate(["SeqTagger", "WDX4", "WDX10"]):
            ax = axes[r_][c_]
            for ri, fc in enumerate(mm.RUNS[model]):
                for scope in ("species", "IVT"):
                    g = t[(t.model == model) & (t.fc == fc) & (t.scope == scope)].set_index("bin").reindex(order)
                    ax.plot(range(len(order)), g[metric], color=mm.FC_COL[fc], ls="-" if scope == "species" else "--", lw=1.6, marker=mm.RUN_MARK[ri], markersize=5.5,
                            markerfacecolor=mm.FC_COL[fc] if scope == "species" else "white", markeredgecolor=mm.FC_COL[fc])
            ax.set_ylim(*ylims[r_]); ax.set_xticks(range(len(order))); ax.set_xticklabels([TICKLAB.get(o, o) for o in order] if r_ == 1 else [], rotation=rot, ha="right" if rot else "center", rotation_mode="anchor")
            if r_ == 0: ax.set_title(model)
            if c_ == 0: ax.set_ylabel(ylab); mm.panel_letter(ax, letters[r_], dx=LDX)
            if r_ == 1 and c_ == 1: ax.set_xlabel(xlabel)
    if legend:
        h = [Line2D([], [], color="0.3", lw=1.6, marker="o", markerfacecolor="0.3", label="species reads"), Line2D([], [], color="0.3", lw=1.6, ls="--", marker="o", markerfacecolor="white", label="IVT reads")]
        h += [Line2D([], [], color=mm.FC_COL[f], lw=1.6, marker=mm.RUN_MARK[ri], markersize=5.5, label=f"run {ri + 1} ({f})")
              for fcs in (mm.RUNS["SeqTagger"], mm.RUNS["WDX4"]) for ri, f in enumerate(fcs)]
        RUNKEY.extend(h)                                                       # drawn once, below the figure

RUNKEY = []
TICKLAB = {"101+": "≥101"}                                                     # tick label only (lengths are whole numbers); tables keep "101+"
LDX = -0.40                                                                    # letters clear of the larger y labels
H_IN = 13.2; T1, B1 = 0.55, 5.55; KEY_Y = 6.75; T2, B2 = 7.45, 12.45; TD = 6.95
if not PRE21:   # A, B and C 10% shorter, then a further 10% (x 0.9 x 0.9); everything below moves up by the difference, and the figure is that much shorter
    dH = (1 - 0.9 * 0.9) * (B1 - T1); B1 -= dH; KEY_Y -= dH; T2 -= dH; B2 -= dH; TD -= dH; H_IN -= dH
fig = plt.figure(figsize=(11.2, H_IN))
def frac(inches): return 1 - inches / H_IN
def tool_block(top, bottom):
    gb = fig.add_gridspec(1, 2, width_ratios=[1.15, 3.0], wspace=0.3, top=frac(top), bottom=frac(bottom), left=0.06, right=0.985)
    gt = gb[0, 1].subgridspec(2, 3, hspace=0.14, wspace=0.32)
    return gb, [[fig.add_subplot(gt[r, c]) for c in range(3)] for r in range(2)]
gb1, axes1 = tool_block(T1, B1); axA = fig.add_subplot(gb1[0, 0])
gb2, axes3 = tool_block(T2, B2)
posA = axA.get_position()
gD = fig.add_gridspec(2, 1, hspace=0.14, top=frac(TD), bottom=frac(B2), left=posA.x0, right=posA.x1)
axDs = [fig.add_subplot(gD[0, 0])]; axDs.append(fig.add_subplot(gD[1, 0], sharex=axDs[0]))
draw(q, LAB, "Mean read quality score", axes1, letters=("B", "C"), rot=45)
draw(p, ["0", "1–100", "101+"], "Estimated poly(A) tail length (nt)", axes3, letters=("E", "F"), ylims=((75, 100), (98, 100.2)), legend=False)
assert p.retention.min() >= 75 and p.precision.min() >= 98
for ax_ in axes3[1]: ax_.set_yticks(np.arange(98, 100.01, 0.5))
# A: quality bin occupancy
ax = axA
for ri, fc in enumerate(mm.FCS):
    for scope in ("species", "IVT"):
        g = q[(q.fc == fc) & (q.scope == scope)].drop_duplicates(["bin"]).set_index("bin").reindex(LAB)
        ax.plot(range(5), g.share_of_reads, color=mm.FC_COL[fc], ls="-" if scope == "species" else "--", lw=1.6, marker="o", markersize=5, markerfacecolor=mm.FC_COL[fc] if scope == "species" else "white")
ax.set_xticks(range(5)); ax.set_xticklabels(LAB, rotation=45, ha="right", rotation_mode="anchor"); ax.set_xlabel("Mean read quality score"); ax.set_ylabel("Ground-truth reads (%)")
(None if NEW17 else ax.set_title("Quality of ground-truth reads", loc="left", fontsize=FS(12, 14))); ax.set_ylim(0, 80 if PRE21 else 70); ax.set_yticks(range(0, 81 if PRE21 else 71, 10))   # the key leaves the plot, so no headroom above the 61% maximum
mm.panel_letter(ax, "A", dx=-0.36, dy=1 + 0.06 * axes1[0][0].get_position().height / ax.get_position().height)
h = [Line2D([], [], color=mm.FC_COL[f], lw=2.5, label=f) for f in mm.FCS] + [Line2D([], [], color="0.3", lw=1.6, label="species"), Line2D([], [], color="0.3", lw=1.6, ls="--", label="IVT")]
hA = h
if PRE21: ax.legend(handles=h, ncol=2, fontsize=FS(10, 12.5), loc="upper left", columnspacing=1.2)   # otherwise below A, boxed (placed at the end)
# D: poly(A) call rate per true barcode, one panel per tool (no demultiplexer involved: the barcode comes from the design)
RUN_OF = {fc: i for fcs in (mm.RUNS["SeqTagger"], mm.RUNS["WDX4"]) for i, fc in enumerate(fcs)}
for k_, (tool, fcs) in enumerate((("SeqTagger", mm.RUNS["SeqTagger"]), ("WarpDemuX", mm.RUNS["WDX4"]))):
    ax = axDs[k_]; rows_ = mm.PANEL_LABELS[tool]; sub = pr[pr.fc.isin(fcs)]
    assert sorted(sub.barcode.unique()) == sorted(rows_) and len(sub) == 16 and set(sub.fc) == set(fcs)
    for _, x in sub.iterrows():
        yy = rows_.index(x.barcode) + (0.16 if x.scope == "species" else -0.16) + (RUN_OF[x.fc] - 0.5) * 0.08
        ax.scatter(x.tail_called_pct, yy, color=mm.FC_COL[x.fc], marker="o" if x.scope == "species" else "s", s=44,
                   facecolor=mm.FC_COL[x.fc] if x.scope == "species" else "white", zorder=3, clip_on=False)
    ax.set_yticks(range(4)); ax.set_yticklabels(rows_); ax.set_ylim(-0.5, 3.5); ax.invert_yaxis(); ax.set_xlim(0, 100); ax.set_ylabel(f"{tool} barcode")
axDs[0].tick_params(labelbottom=False); axDs[1].set_xlabel("Reads with an estimated poly(A) tail (%)")
(None if NEW17 else axDs[0].set_title("Poly(A) tail estimation", loc="left", fontsize=FS(12, 14))); mm.panel_letter(axDs[0], "D", dx=-0.36)
axDs[0].legend(handles=[Line2D([], [], marker="o", ls="", color="0.3", label="species"), Line2D([], [], marker="s", ls="", color="0.3", markerfacecolor="white", label="IVT")], fontsize=FS(10, 12.5), loc="upper left")
# the key of B, C, E and F between the two blocks, under the tool panels, grouped by column (read type, SeqTagger runs, WarpDemuX runs)
mid = axes1[1][1].get_position()
fig.legend(handles=RUNKEY, ncol=3, loc="center", bbox_to_anchor=((mid.x0 + mid.x1) / 2, frac(KEY_Y)), fontsize=FS(11, 12.5), columnspacing=2.2, handlelength=2.6)
if not PRE21:   # A shorter, its key below it in a box; A's height solved so that the box ends just above D's letter and title
    GAP = 0.12 * fig.dpi; FIG_H = fig.get_size_inches()[1] * fig.dpi
    for _ in range(4):
        fig.canvas.draw(); r = fig.canvas.get_renderer(); pA = axA.get_position()
        if axA.get_legend(): axA.get_legend().remove()
        xb = min(t.get_window_extent(r).y0 for t in [axA.xaxis.label] + axA.get_xticklabels())
        legA = axA.legend(handles=hA, ncol=2, fontsize=12.5, loc="upper center", bbox_to_anchor=((pA.x0 + pA.x1) / 2, (xb - GAP) / FIG_H), bbox_transform=fig.transFigure,
                          frameon=True, fancybox=False, edgecolor="0.3", framealpha=1, columnspacing=1.2); legA.get_frame().set_linewidth(0.8)
        fig.canvas.draw(); lb = legA.get_window_extent(r).y0
        dtop = max(t.get_window_extent(r).y1 for t in [axDs[0]._left_title] + [t_ for t_ in axDs[0].texts if t_.get_text() == "D"])
        slack = (lb - (dtop + GAP)) / FIG_H                                    # figure fraction left between the box and D
        if abs(slack) * H_IN < 0.005: break
        axA.set_position([pA.x0, pA.y1 - (pA.height + slack), pA.width, pA.height + slack])
    tA = [t for t in axA.texts if t.get_text() == "A"][0]; tA.set_y(1 + 0.06 * axes1[0][0].get_position().height / axA.get_position().height)   # level with B's letter again
    print(f"A: {axA.get_position().height * H_IN:.2f} in tall (was {B1 - T1:.2f}); box {(lb - dtop) / fig.dpi:.2f} in above D")
OUT = os.path.join(mm.OUT, "FigS04_quality_polyA" + ("_pre21nov" if PRE21 else "" if NEW17 else "_pre17dec") + ".png")                # as mm.save, which the build used
fig.savefig(OUT, dpi=300, bbox_inches="tight"); fig.savefig(OUT[:-4] + ".pdf", bbox_inches="tight"); print("wrote", OUT)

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
# mm.register("quality", v, "f04_quality.py")   (the working copy registers nothing; the build holds the values)
pd.set_option("display.width", 250)
print(q[q.scope == "species"].pivot_table(index=["model", "fc"], columns="bin", values=["retention", "precision"], observed=True).round(1).to_string())
print(pr.pivot_table(index=["panel_index"], columns=["fc", "scope"], values="tail_called_pct").round(1).to_string())
