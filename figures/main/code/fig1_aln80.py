"""Figure 1 (Fig1_design_reference_sets), "Study design and ground-truth read sets". Panels A and B are artwork (../../data/artwork); C to E are drawn here."""
import os, sys, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mm_common as mm
plt = mm.style()
import matplotlib as _m; _m.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 9})   # one size up throughout
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde
from PIL import Image
OUTD = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output"); os.makedirs(OUTD, exist_ok=True)
PRE19 = os.environ.get("FIG1_PRE19NOV", "0") == "1"
PRESWEEP = os.environ.get("FIG1_PRESWEEP", "0") == "1"; SWEEP = not (PRE19 or PRESWEEP)
if SWEEP: plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11})
F = (lambda old, new: new) if SWEEP else (lambda old, new: old)
OLDART = os.environ.get("FIG1_OLDART", "0") == "1"; NEWART = SWEEP and not OLDART
ARTV = os.environ.get("FIG1_ART", "v3" if (mm.SPECIES_OLD or os.environ.get("FIG1_FILL") == "0" or os.environ.get("FIG1_IVTGREY") == "0") else "v4"); ART = f"_{ARTV}" if NEWART else ""; V4 = NEWART and ARTV == "v4"
FILL = NEWART and (V4 or os.environ.get("FIG1_FILL", "1" if ARTV == "v3" else "0") == "1")   # A's letter in line with C's and A and B enlarged together until B's right edge meets E's; the top row grows upward, C to E keep their size and place; the default with v3, FIG1_FILL=0 redraws v3 in the previous layout (to *_nofill)
IVTGREY = FILL and not V4 and os.environ.get("FIG1_IVTGREY", "1") == "1"   # B's four IVT squiggles in one grey (desaturation alone left four shades, from their colours' lightness, which meant nothing); FIG1_IVTGREY=0 redraws the figure finalised that morning (to *_ivtshades)
def LETTER(ax, letter, dx=-0.12, dy=1.06):
    if SWEEP: return ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="left")
    mm.panel_letter(ax, letter, dx=dx, dy=dy)
IVT_LABEL = {} if PRE19 else {"mRFP1": "mRFP"}; SFX = "_pre19nov" if PRE19 else ("_presweep" if PRESWEEP else ("_oldart" if OLDART else (("_v2art" if ARTV == "v2" else "") + ("_fill" if FILL and ARTV == "v2" else "") + ("_nofill" if ARTV == "v3" and not FILL else "") + ("_ivtshades" if FILL and not V4 and not IVTGREY else "") + ("_oldspecies" if ARTV == "v3" and FILL and IVTGREY else ""))))
import print_sizes as ps; PRE21 = os.environ.get("FIG1_PRE21NOV") == "1"; NEW21 = V4 and not PRE21   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving); FIG1_PRE21NOV=1 redraws the figure finalised that morning (to *_pre21nov)
if V4 and PRE21: SFX += "_pre21nov"
NEW16 = NEW21 and os.environ.get("FIG1_PRE16DEC") != "1"   # no plot titles on C, D and E; FIG1_PRE16DEC=1 redraws the figure as finalised before (to *_pre16dec)
if NEW21 and not NEW16: SFX += "_pre16dec"
if NEW21: ps.use_arial()
N = json.load(open(mm.TAB + "/numbers.json")); des = pd.read_csv(mm.TAB + "/T11_design.tsv", sep="\t")
DEVICE = {"FC1": "MinION Mk1B", "FC2": "MinION Mk1D", "FC3": "MinION Mk1B", "FC4": "MinION Mk1D"}; DAY = {"FC1": "run day 1", "FC2": "run day 1", "FC3": "run day 2", "FC4": "run day 2"}
reads = {fc: N[f"design.reads_{fc}"]["value"] for fc in mm.FCS}
fig = plt.figure(figsize=(12.4, 9.6)); outer = fig.add_gridspec(2, 1, height_ratios=[1.25, 1], hspace=0.3, left=0.06, right=0.985, top=0.965, bottom=0.125)   # top row 11% taller so that B's artwork (height-limited) renders one font size larger; A keeps its size via a padded sub-grid
top = outer[0].subgridspec(1, 10, wspace=0.25); bot = outer[1].subgridspec(1, 3, width_ratios=([0.80, 1.07, 0.93] if NEW21 else [0.874, 0.963, 0.963]),   # D wider, so that "Arabidopsis" and "Human" clear each other at the larger size
    wspace=F(0.4, 0.3))   # D and E 10% narrower, C takes the difference
ASSETS = os.path.join(mm.ROOT, "data", "artwork")
ax = fig.add_subplot(top[0, 0:3]); ax.set_axis_off(); ax.grid(False)   # A fills the row like B, so both artworks render 11% larger than before
if os.path.exists(os.path.join(ASSETS, f"fig1_A{ART}.png")): im = Image.open(os.path.join(ASSETS, f"fig1_A{ART}.png")).convert("RGBA"); print(f"A from assets/fig1_A{ART}.png")
else: im = Image.open(os.path.join(mm.ROOT, "versions", "D_proposed", "draft", "biorxiv_fig1.png")).convert("RGBA").crop((100, 60, 1345, 2010)); print("A cropped from the preprint figure")
ax.imshow(im)
if not os.path.exists(os.path.join(ASSETS, f"fig1_A{ART}.png")): ax.set_title("Overview", loc="left", fontsize=10); mm.panel_letter(ax, "A", dx=-0.04, dy=1.0)
ax = fig.add_subplot(top[0, 3:]); ax.set_axis_off(); ax.grid(False); ax.set_anchor("W")
if os.path.exists(os.path.join(ASSETS, f"fig1_B{ART}.png")):
    from scipy import ndimage
    arr = np.array(Image.open(os.path.join(ASSETS, f"fig1_B{ART}.png")).convert("RGBA")).astype(float); Hb = arr.shape[0]
    rgbB, alB = arr[..., :3], arr[..., 3]; Lb = rgbB.mean(axis=2); satB = rgbB.max(axis=2) - rgbB.min(axis=2)
    mk = (satB < 18) & (Lb > 70) & (Lb < 238) & (alB > 0) & (np.arange(Hb)[:, None] < int(Hb * 0.72))
    labB, nB = ndimage.label(mk); sizesB = ndimage.sum(mk, labB, range(1, nB + 1)); keepB = np.isin(labB, np.where(sizesB > 150)[0] + 1)
    rowsB = np.where(keepB.sum(axis=1) > 0)[0]; bandsB = []; st = pv = rowsB[0]
    for y in rowsB[1:]:
        if y - pv > 6: bandsB.append((st, pv)); st = y
        pv = y
    bandsB.append((st, pv)); bandsB = sorted(sorted([bb for bb in bandsB if bb[1] - bb[0] > 8], key=lambda bb: -(bb[1] - bb[0]))[:4])
    outB = np.concatenate([np.repeat(Lb[..., None], 3, axis=2), alB[..., None]], axis=2) if not V4 else arr.copy()   # v4: the adapted artwork as it is
    for (y0, y1), sp in ([] if V4 else zip(bandsB, ["Arabidopsis", "human", "mouse", "yeast"] if NEWART else ["Arabidopsis", "mouse", "human", "yeast"])):
        sel = keepB.copy(); sel[:y0] = False; sel[y1 + 1:] = False; col = np.array([int(mm.SPECIES_COL_OCT25[sp][i:i + 2], 16) for i in (1, 3, 5)], float)
        shade = np.clip((Lb[sel] - 60) / 150.0, 0.25, 1.0)[:, None]; outB[..., :3][sel] = col * shade + (1 - shade) * col * 0.45
    if IVTGREY:   # the squiggles are the only coloured pixels above the devices (16, one per row and flow cell); each keeps its anti-aliasing, in the darkest one's grey (AmpR's)
        satS = (satB > 30) & (np.arange(Hb)[:, None] < int(Hb * 0.72)); labS, nS = ndimage.label(ndimage.binary_dilation(satS, iterations=2)); assert nS == 16, nS
        cores = []
        for i in range(1, nS + 1):
            selS = labS == i; core = rgbB[selS & satS]; cores.append((selS, core[np.argsort(core.mean(axis=1))[:max(5, len(core) // 10)]].mean(axis=0)))
        G = min(c.mean() for _, c in cores)
        for selS, c in cores:
            ch = int(np.argmax(255 - c)); a = np.clip((255 - rgbB[..., ch][selS]) / (255 - c[ch]), 0, 1); outB[..., :3][selS] = (255 - a * (255 - G))[:, None]
    ax.imshow(Image.fromarray(outB.clip(0, 255).astype(np.uint8))); print(f"B from assets/fig1_B{ART}.png, " + ("as it is, the adapted artwork" if V4 else "desaturated with species-tinted icons") + " (carries its own letter; check that it shows the corrected design)")
    FCS_DRAWN = []
else: ax.set_xlim(0, 4); ax.set_ylim(0, 5.6); FCS_DRAWN = list(mm.FCS)
for j, fc in enumerate(FCS_DRAWN):
    tool = mm.TOOL_OF_FC[fc]
    ax.add_patch(FancyBboxPatch((j + 0.04, 0.05), 0.92, 5.4, boxstyle="round,pad=0.0,rounding_size=0.04", fc="white", ec="0.75", lw=0.8))
    ax.add_patch(Rectangle((j + 0.04, 4.42), 0.92, 1.03, fc=mm.FC_COL[fc], ec="none", alpha=0.95))
    ax.text(j + 0.5, 5.2, f"{fc}  ·  {tool}", ha="center", va="center", color="white", fontsize=10, fontweight="bold")
    ax.text(j + 0.5, 4.9, f"{DEVICE[fc]}, {DAY[fc]}", ha="center", va="center", color="white", fontsize=8)
    ax.text(j + 0.5, 4.62, f"{reads[fc]/1e6:.2f} M basecalled reads", ha="center", va="center", color="white", fontsize=7.5)
    ax.text(j + 0.12, 4.2, "barcode", fontsize=7.5, color="0.35", va="center"); ax.text(j + 0.40, 4.2, "sample", fontsize=7.5, color="0.35", va="center"); ax.text(j + 0.77, 4.2, "IVT", fontsize=7.5, color="0.35", va="center")
    for i in range(4):
        y = 3.5 - i * 0.98; sp = mm.SPECIES_AT[fc][i]
        ax.add_patch(FancyBboxPatch((j + 0.09, y - 0.27), 0.25, 0.54, boxstyle="round,pad=0.0,rounding_size=0.05", fc=mm.BC_COL[i], ec="none"))
        ax.text(j + 0.215, y, mm.PANEL_LABELS[tool][i], ha="center", va="center", color="white", fontsize=8, fontweight="bold")
        ax.text(j + 0.40, y + 0.12, mm.SPECIES_LONG[sp], fontsize=8.5, va="center", style="italic"); ax.text(j + 0.40, y - 0.17, f"({mm.SPECIES_COMMON[sp]})", fontsize=7.5, va="center", color="0.35")
        ax.text(j + 0.77, y, mm.IVT_OF_SPECIES[sp], fontsize=8.5, va="center")
if FCS_DRAWN: ax.set_title("Barcode assignments per flow cell", loc="left", fontsize=10); mm.panel_letter(ax, "B", dx=-0.02, dy=1.0)
# ---- C: the share of each flow cell's reads that reach the reference set, with the one-line definition of a reference read
ax = fig.add_subplot(bot[0, 0]); cats = ["species ground truth", "IVT ground truth", "mapped, no label", "unmapped"]; cols = ["0.45", "0.1", "0.72", "0.9"]   # greys only: blue and green mean flow cell in D and E
dd = mm.load(["fc", "scope_primary", "ref_mapq60", "ref", "scope"]); bottom = np.zeros(4); shares = {}      # "ref" and "scope" are the selected set's (MM_REF); under aln80 scope is the primary-alignment scope
# per-flow-cell read counts, written beside Supplementary Table 1 (the design table holds reference reads per sample, not totals)
rows_fc = []
for fc in mm.FCS:
    x = dd[dd.fc == fc]; sp = x.scope_primary == "species"; iv = x.scope_primary == "IVT"
    rows_fc.append(dict(flow_cell=fc, basecalled_reads=len(x), unmapped=int((~(sp | iv)).sum()), mapped_species=int(sp.sum()), mapped_IVT=int(iv.sum()),
                        uniquely_mapped_species=int((sp & x.ref_mapq60).sum()), uniquely_mapped_IVT=int((iv & x.ref_mapq60).sum()),
                        reference_species=int((x.ref & (x.scope == "species")).sum()), reference_IVT=int((x.ref & (x.scope == "IVT")).sum()),
                        removed_by_80pct_rule=int((x.ref_mapq60 & ~x.ref).sum())))
tfc = pd.DataFrame(rows_fc); tfc["reference_share_pct"] = 100 * (tfc.reference_species + tfc.reference_IVT) / tfc.basecalled_reads; tfc["IVT_share_of_reference_pct"] = 100 * tfc.reference_IVT / (tfc.reference_species + tfc.reference_IVT)
tfc.to_csv(os.path.join(OUTD, "S1_table_flow_cells.tsv"), sep="\t", index=False, float_format="%.2f"); print(tfc.to_string(index=False))
for k, cat in enumerate(cats):
    v = []
    for fc in mm.FCS:
        x = dd[dd.fc == fc]; tot = len(x); mapped = x.scope_primary.isin(["species", "IVT"]).sum(); rs = (x.ref & (x.scope == "species")).sum(); ri = (x.ref & (x.scope == "IVT")).sum()
        v.append({"unmapped": 100 * (tot - mapped) / tot, "mapped, no label": 100 * (mapped - rs - ri) / tot, "species ground truth": 100 * rs / tot, "IVT ground truth": 100 * ri / tot}[cat]); shares.setdefault(fc, {})[cat] = v[-1]
    ax.bar(range(4), v, bottom=bottom, color=cols[k], edgecolor="white", lw=0.5, label=cat, width=0.68); bottom += np.array(v)
ax.set_xticks(range(4)); ax.set_xticklabels(mm.FCS); ax.set_ylim(0, 100); ax.set_yticks([0, 25, 50, 75, 100]); ax.set_ylabel("Proportion of basecalled reads (%)"); ax.grid(axis="x", visible=False)
ax.legend(fontsize=F(8.8, 10.5), loc="upper center", bbox_to_anchor=(0.5, F(-0.14, -0.16)), ncol=2, frameon=False, handlelength=1.2, columnspacing=0.9)
(None if NEW16 else ax.set_title("Reads reaching\nthe ground-truth set", loc="left", linespacing=1.1)); LETTER(ax, "C", dx=F(-0.2, -0.24), dy=F(1.06, 1.08))
# ---- D, E: shares
for k, (sc, names, title, col) in enumerate((("species", mm.SPECIES, "Species ground-truth reads", "species_share"), ("IVT", mm.IVTS, "IVT ground-truth reads", "IVT_share"))):
    ax = fig.add_subplot(bot[0, 1 + k]); w = 0.2
    for j, fc in enumerate(mm.FCS):
        g = des[des.flow_cell == fc]
        v = [float(g[(g.species if sc == "species" else g.IVT) == o][col].iloc[0]) for o in names]
        ax.bar(np.arange(4) + (j - 1.5) * w, v, width=w, color=mm.FC_COL[fc], label=fc)
    ax.set_xticks(range(4)); ax.set_xticklabels([mm.SPECIES_COMMON[o].capitalize() if sc == "species" else IVT_LABEL.get(o, o) for o in names]); ax.set_ylabel(f"Share of the library's {sc} ground-truth reads (%)" if not SWEEP else f"Share of the library's {sc}\nground-truth reads (%)")
    ax.set_ylim(0, 50); ax.axhline(25, color="#5C3A1E", ls="--", lw=1.3); (None if NEW16 else ax.set_title(title, loc="left")); ax.grid(axis="x", visible=False); LETTER(ax, "DE"[k], dx=F(-0.18, -0.24), dy=F(1.06, 1.08))
    if k == 0: ax.legend(fontsize=F(8.5, 10.5), loc="upper right", ncol=2, frameon=False, handlelength=1.2, columnspacing=0.9)
    ax.text(1.5 if k == 0 else 2.5, 26.0, "Assuming equally\ndistributed reads", fontsize=F(8, 10.5), color="#5C3A1E", ha="center", va="bottom", linespacing=1.15)
if NEW21:   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving)
    _sc, _raised = ps.enforce(fig); print(f"print sizes: scale x{_sc:.3f}, raised {_raised}")
if FILL:   # A from C's letter, B up to E's right edge, a fixed gap between them; the scale that fills the width sets the top row's height
    assert len(fig.axes) == 5; axA, axB, axC, axE = fig.axes[0], fig.axes[1], fig.axes[2], fig.axes[4]
    fig.canvas.draw(); rr = fig.canvas.get_renderer(); W0, H0 = fig.get_size_inches(); cell = outer[0].get_position(fig)
    xc = [t for t in axC.texts if t.get_text() == "C"][0].get_window_extent(rr).x0 / fig.dpi; xe = axE.get_position().x1 * W0
    wA, hA = Image.open(os.path.join(ASSETS, f"fig1_A{ART}.png")).size; wB, hB = Image.open(os.path.join(ASSETS, f"fig1_B{ART}.png")).size
    GAP = 0.35; h = (xe - xc - GAP) / (wA / hA + wB / hB); yb = cell.y0 * H0; H1 = H0 + h - cell.height * H0
    keep = {a: a.get_position() for a in fig.axes[2:]}; fig.set_size_inches(W0, H1)
    for a, p in keep.items(): a.set_position([p.x0, p.y0 * H0 / H1, p.width, p.height * H0 / H1])
    axA.set_position([xc / W0, yb / H1, h * wA / hA / W0, h / H1]); axB.set_position([(xe - h * wB / hB) / W0, yb / H1, h * wB / hB / W0, h / H1])
    for a in fig.axes[2:]:   # C to E's letters grow with A and B, so that all five stay the same size (16 pt matched the artwork's letters at the old scale)
        for t in a.texts:
            if t.get_text() in ("C", "D", "E"): t.set_fontsize(t.get_fontsize() * h / (cell.height * H0))
    print(f"fill: top row {cell.height * H0:.3f} -> {h:.3f} in (x{h / (cell.height * H0):.3f}); figure height {H0:.2f} -> {H1:.2f} in")
if NEW21:   # Arial, nothing under 7 pt and titles at least 8 pt printed at 17.5 cm (print_sizes.py: Arial before drawing, sizes raised to their floors before saving)
    _sc, _raised = ps.enforce(fig); print(f"print sizes: scale x{_sc:.3f}, raised {_raised}")
fig.savefig(os.path.join(OUTD, f"Fig1_design_reference_sets{SFX}.png"), dpi=300, bbox_inches="tight"); fig.savefig(os.path.join(OUTD, f"Fig1_design_reference_sets{SFX}.pdf"), bbox_inches="tight"); print("wrote", f"Fig1_design_reference_sets{SFX}")

# ---- standalone panels C, D, E for Illustrator (vector PDF, larger tick and label text), drawn from the same data as the figure
import matplotlib as _mpl
PANEL_DIR = os.path.join(OUTD, f"Fig1_panels{SFX}"); os.makedirs(PANEL_DIR, exist_ok=True)
with _mpl.rc_context({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 11, "axes.labelsize": 12, "xtick.labelsize": 11, "ytick.labelsize": 11, "axes.titlesize": 12, "legend.fontsize": 9.5}):
    # C
    f, a = plt.subplots(figsize=(3.6, 4.6)); bottom = np.zeros(4)
    for k, cat in enumerate(cats):
        v = [shares[fc][cat] for fc in mm.FCS]; a.bar(range(4), v, bottom=bottom, color=cols[k], edgecolor="white", lw=0.5, label=cat, width=0.68); bottom += np.array(v)
    a.set_xticks(range(4)); a.set_xticklabels(mm.FCS); a.set_ylim(0, 100); a.set_yticks([0, 25, 50, 75, 100]); a.set_ylabel("Proportion of basecalled reads (%)"); a.grid(axis="x", visible=False)
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2, frameon=False, handlelength=1.2, columnspacing=1.0); a.set_title("Reads reaching the ground-truth set", loc="left")
    f.savefig(os.path.join(PANEL_DIR, "Fig1C_reference_shares.pdf"), bbox_inches="tight"); plt.close(f)
    # D, E
    for k, (sc, names, title, col, fname) in enumerate((("species", mm.SPECIES, "Species ground-truth reads", "species_share", "Fig1D_species_shares.pdf"), ("IVT", mm.IVTS, "IVT ground-truth reads", "IVT_share", "Fig1E_IVT_shares.pdf"))):
        f, a = plt.subplots(figsize=(5.6, 4.6)); w = 0.2
        for j, fc in enumerate(mm.FCS):
            g = des[des.flow_cell == fc]; v = [float(g[(g.species if sc == "species" else g.IVT) == o][col].iloc[0]) for o in names]
            a.bar(np.arange(4) + (j - 1.5) * w, v, width=w, color=mm.FC_COL[fc], label=fc)
        a.set_xticks(range(4)); a.set_xticklabels([mm.SPECIES_COMMON[o].capitalize() if sc == "species" else IVT_LABEL.get(o, o) for o in names]); a.set_ylabel("Ground-truth reads proportion per species (%)" if sc == "species" else "Ground-truth reads proportion per IVT (%)")
        a.set_ylim(0, 50); a.axhline(25, color="#5C3A1E", ls="--", lw=1.4); a.grid(axis="x", visible=False)   # no panel title in the standalone PDFs
        if k == 0: a.legend(loc="upper right", ncol=2, frameon=False, handlelength=1.2, columnspacing=0.9)
        a.text(1.5 if k == 0 else 2.5, 26.0, "Assuming equally\ndistributed reads", fontsize=9.5, color="#5C3A1E", ha="center", va="bottom", linespacing=1.15)
        f.savefig(os.path.join(PANEL_DIR, fname), bbox_inches="tight"); plt.close(f)
print("wrote Fig1_panels/Fig1C_reference_shares.pdf, Fig1D_species_shares.pdf, Fig1E_IVT_shares.pdf (vector, editable text)")
