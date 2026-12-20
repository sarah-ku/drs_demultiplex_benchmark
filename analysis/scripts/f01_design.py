"""Figure 1. Study design and reference read sets. Also writes the design and count tables and registers numbers."""
import numpy as np, pandas as pd
import mm_common as mm
plt = mm.style()
from matplotlib.patches import FancyBboxPatch, Rectangle

d = mm.load(["fc", "scope", "origin", "exp", "ref", "mapq"])
tot = d.groupby("fc", observed=True).size().reindex(mm.FCS)
scope_all = d.groupby("scope", observed=True).size()
r = d[d.ref]
cnt = r.groupby(["fc", "scope", "origin"], observed=True).size().rename("reads").reset_index()
mm.write_table(cnt, "T10_reference_reads")
mq = d[d.scope.isin(["species", "IVT"]) & (d.mapq >= 60)].groupby(["scope", "fc"], observed=True).size()
rf = r.groupby(["scope", "fc"], observed=True).size()
mapped = d[d.scope.isin(["species", "IVT"])].groupby(["scope", "fc"], observed=True).size()
removed = (mq - rf)
DEVICE = {"FC1": "MinION Mk1B", "FC2": "MinION Mk1D", "FC3": "MinION Mk1B", "FC4": "MinION Mk1D"}
DAY = {"FC1": "run day 1", "FC2": "run day 1", "FC3": "run day 2", "FC4": "run day 2"}
rows = []
for fc in mm.FCS:
    tool = mm.TOOL_OF_FC[fc]
    for i in range(4):
        sp = mm.SPECIES_AT[fc][i]
        rows.append(dict(flow_cell=fc, workflow=tool, device=DEVICE[fc], day=DAY[fc], barcode=mm.PANEL_LABELS[tool][i], species=sp, IVT=mm.IVT_OF_SPECIES[sp],
                         species_reference_reads=int(cnt[(cnt.fc == fc) & (cnt.origin == sp)].reads.iloc[0]),
                         IVT_reference_reads=int(cnt[(cnt.fc == fc) & (cnt.origin == mm.IVT_OF_SPECIES[sp])].reads.iloc[0])))
des = pd.DataFrame(rows); mm.write_table(des, "T11_design")
for sc, col in (("species", "species_reference_reads"), ("IVT", "IVT_reference_reads")):
    des[f"{sc}_share"] = des.groupby("flow_cell")[col].transform(lambda v: 100 * v / v.sum())
mm.write_table(des, "T11_design")

fig = plt.figure(figsize=(11.2, 7.6))
gs = fig.add_gridspec(2, 3, height_ratios=[1.05, 1], hspace=0.42, wspace=0.34, left=0.06, right=0.985, top=0.95, bottom=0.09)
ax = fig.add_subplot(gs[0, :]); ax.set_axis_off(); ax.set_xlim(0, 4); ax.set_ylim(0, 5.6); ax.grid(False)
for j, fc in enumerate(mm.FCS):
    tool = mm.TOOL_OF_FC[fc]
    ax.add_patch(FancyBboxPatch((j + 0.04, 0.05), 0.92, 5.4, boxstyle="round,pad=0.0,rounding_size=0.04", fc="white", ec="0.75", lw=0.8))
    ax.add_patch(Rectangle((j + 0.04, 4.62), 0.92, 0.83, fc=mm.FC_COL[fc], ec="none", alpha=0.95))
    ax.text(j + 0.5, 5.17, f"{fc}  ·  {tool}", ha="center", va="center", color="white", fontsize=10, fontweight="bold")
    ax.text(j + 0.5, 4.83, f"{DEVICE[fc]}, {DAY[fc]}", ha="center", va="center", color="white", fontsize=8)
    ax.text(j + 0.12, 4.33, "barcode", fontsize=7.5, color="0.35", va="center"); ax.text(j + 0.40, 4.33, "sample", fontsize=7.5, color="0.35", va="center")
    ax.text(j + 0.77, 4.33, "IVT", fontsize=7.5, color="0.35", va="center")
    for i in range(4):
        y = 3.55 - i * 1.0; sp = mm.SPECIES_AT[fc][i]
        ax.add_patch(FancyBboxPatch((j + 0.09, y - 0.27), 0.25, 0.54, boxstyle="round,pad=0.0,rounding_size=0.05", fc=mm.BC_COL[i], ec="none"))
        ax.text(j + 0.215, y, mm.PANEL_LABELS[tool][i], ha="center", va="center", color="white", fontsize=8, fontweight="bold")
        ax.text(j + 0.40, y + 0.12, mm.SPECIES_LONG[sp], fontsize=8.5, va="center", style="italic")
        ax.text(j + 0.40, y - 0.17, f"({mm.SPECIES_COMMON[sp]})", fontsize=7.5, va="center", color="0.35")
        ax.text(j + 0.77, y, mm.IVT_OF_SPECIES[sp], fontsize=8.5, va="center")
ax.set_title("Barcode assignments per flow cell", loc="left", fontsize=10); mm.panel_letter(ax, "A", dx=-0.02, dy=1.0)

ax = fig.add_subplot(gs[1, 0])
ax.bar(range(4), tot.values / 1e6, color=[mm.FC_COL[f] for f in mm.FCS], width=0.7)
ax.set_xticks(range(4)); ax.set_xticklabels(mm.FCS); ax.set_ylabel("Basecalled reads (millions)"); ax.set_title("Reads per flow cell", loc="left"); ax.grid(axis="x", visible=False)
mm.panel_letter(ax, "B", dx=-0.17)
for k, (sc, names, title, scale, unit) in enumerate((("species", mm.SPECIES, "Species reference reads", 1e6, "millions"), ("IVT", mm.IVTS, "IVT reference reads", 1e3, "thousands"))):
    ax = fig.add_subplot(gs[1, 1 + k]); w = 0.2
    for j, fc in enumerate(mm.FCS):
        v = [cnt[(cnt.fc == fc) & (cnt.origin == o)].reads.iloc[0] / scale for o in names]
        ax.bar(np.arange(4) + (j - 1.5) * w, v, width=w, color=mm.FC_COL[fc], label=fc)
    ax.set_xticks(range(4)); ax.set_xticklabels([mm.SPECIES_COMMON[o].capitalize() if sc == "species" else o for o in names])
    ax.set_ylabel(f"Reference reads ({unit})"); ax.set_title(title, loc="left"); ax.grid(axis="x", visible=False)
    if k == 0: ax.legend(ncol=4, loc="lower left", bbox_to_anchor=(0.0, 1.10), handlelength=1.0, columnspacing=0.8, fontsize=7.5, borderaxespad=0)
    ax.tick_params(axis="x", length=0)
    mm.panel_letter(ax, "CD"[k], dx=-0.17)
mm.save(fig, "Fig1_design_reference_sets")

vals = {"reads_total": int(tot.sum()), "species_ref": int((r.scope == "species").sum()), "ivt_ref": int((r.scope == "IVT").sum()),
        "species_all": int(scope_all["species"]), "ivt_all": int(scope_all["IVT"]), "unmapped_all": int(scope_all["unmapped"]),
        "mapped_pct": 100 * (scope_all["species"] + scope_all["IVT"]) / tot.sum(),
        "removed80_species_pct": 100 * removed["species"].sum() / mq["species"].sum(), "removed80_ivt_pct": 100 * removed["IVT"].sum() / mq["IVT"].sum(),
        "mapq60_species_pct_min": float((100 * mq["species"] / mapped["species"]).min()), "mapq60_species_pct_max": float((100 * mq["species"] / mapped["species"]).max()),
        "mapq60_ivt_pct_min": float((100 * mq["IVT"] / mapped["IVT"]).min()), "mapq60_ivt_pct_max": float((100 * mq["IVT"] / mapped["IVT"]).max()),
        "ivt_ref_share_of_ref_pct": 100 * (r.scope == "IVT").sum() / len(r)}
for fc in mm.FCS:
    vals[f"reads_{fc}"] = int(tot[fc]); vals[f"species_ref_{fc}"] = int(rf["species"][fc]); vals[f"ivt_ref_{fc}"] = int(rf["IVT"][fc])
for _, x in des.iterrows():
    vals[f"share_species_{x.flow_cell}_{x.species}"] = x.species_share; vals[f"share_ivt_{x.flow_cell}_{x.species}"] = x.IVT_share
    vals[f"n_species_{x.flow_cell}_{x.species}"] = int(x.species_reference_reads); vals[f"n_ivt_{x.flow_cell}_{x.species}"] = int(x.IVT_reference_reads)
vals["species_share_min"] = float(des.species_share.min()); vals["species_share_max"] = float(des.species_share.max())
vals["ivt_share_min"] = float(des.IVT_share.min()); vals["ivt_share_max"] = float(des.IVT_share.max())
mm.register("design", vals, "f01_design.py")
print(des.round(1).to_string()); print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in vals.items() if not k.startswith(("share_", "n_"))})
