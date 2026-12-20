"""Supplementary Figure 7, "IVT normalisation: predicting the precision of each barcode at every cutoff and choosing the cutoff, shown for WDX4, run 1 at a 99% target precision"."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mm_common as mm, mm_calib as mc; os.makedirs(mm.OUT, exist_ok=True)
plt = mm.style()
TS, FT, EQ, LS = 13, 15, 16, 17                                                   # smallest text, titles, text carrying subscripts, panel letters (pt)
plt.rcParams.update({"font.family": "Arial", "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial", "mathtext.cal": "Arial",
                     "font.size": TS, "xtick.labelsize": TS, "ytick.labelsize": TS, "axes.labelsize": TS, "legend.fontsize": TS, "legend.title_fontsize": TS})
from matplotlib.patches import Rectangle, FancyArrowPatch; from matplotlib.lines import Line2D; from matplotlib.colors import LinearSegmentedColormap
W = os.path.dirname(os.path.abspath(__file__))
# ---- data, as w114_concept_precision_targeting_grid.py
cubes = mm.load_cubes(); D = mc.Data(cubes, "WDX4"); fc = "FC1"; G = D.G; T = 99.0; x = np.arange(G) / 1000
C = D.I[fc]; SI = mm.suf(C); Kin = C.sum(2).sum(1); Rin = mc.shrink_cum(C) / Kin[:, None, None]; R0 = Rin[:, :, 0]; S = D.S[fc]; cumS = mm.suf(S); m = S.sum(0).sum(1)
n = np.linalg.solve(R0.T, m); p = n / n.sum(); P, Gd = mc.predict(D, fc, "abundance-corrected", abundance="matrix"); q = mc.select(P, Gd, T); ev = mc.evaluate(D, fc, q); tb = 2
names = [mm.SPECIES_COMMON[mm.SPECIES_AT[fc][a]] for a in range(4)]; col = [mm.SPECIES_COL[s] for s in names]; B = [str(b) for b in mm.WDX_BC]; bc = lambda a: f"bc0{B[a]}"
assert not mm.SPECIES_OLD, "the re-laid-out figure is drawn in the 21 November colours only"
tcol = [mm.SPECIES_TEXT_NOV21[s] for s in names]
GREY = "0.3"; reds = plt.cm.Reds; cmaps = [LinearSegmentedColormap.from_list(f"rib{b}", ["white", col[b]]) for b in range(4)]
qp = int(round(mm.WDX4_CUTS[mm.WDX_BC[tb]][mm.WDX4_TIERS.index(99.0)] * 1000))
# ---- canvas (inches) and text helpers (as w110_sample_proportions_v2.py)
FW, FH = 12.4, 12.4
fig = plt.figure(figsize=(FW, FH), dpi=300); ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off(); ax.set_xlim(0, FW); ax.set_ylim(0, FH); ax.patch.set_alpha(0)
r_ = fig.canvas.get_renderer()
def tw(s, **kw):                                                                  # a text's width as drawn (inches)
    t = ax.text(0, 0, s, **kw); w = t.get_window_extent(renderer=r_).width / fig.dpi; t.remove(); return w
SP, BEAR, KERN = 0.278, 0.07, 0.04                                                 # Arial's space and an allowance for side bearings, in ems
def rich(x, y, pieces, ha="center", size=EQ, **kw):
    """One line of text pieces side by side on a common baseline y (inches); a piece is (text, options), sub=True for a subscript (TS pt,
    lowered by 0.22 of the line's size). Each piece is placed at draw time against the drawn right edge of the one before; outer spaces
    become offsets (SP an em each, plus BEAR; KERN where pieces join without a space). The total width is measured only to align the line."""
    items = []
    for txt, o in pieces:
        o = dict(kw, **o); sub = o.pop("sub", False); core = txt.strip(" ")
        items.append(dict(core=core, fs=TS if sub else size, dy=-0.22 * size if sub else 0.0, lead=len(txt) - len(txt.lstrip(" ")), trail=len(txt) - len(txt.rstrip(" ")), o=o))
    gaps = [0.0]
    for p0, p1 in zip(items, items[1:]):
        nsp = p0["trail"] + p1["lead"]; gaps.append((nsp * SP + BEAR) * size if nsp else KERN * size)
    total = sum(tw(it["core"], fontsize=it["fs"], **it["o"]) for it in items) + sum(gaps) / 72
    x0 = {"center": x - total / 2, "right": x - total, "left": x}[ha]; prev = None
    for it, g in zip(items, gaps):
        if prev is None: prev = ax.text(x0, y + it["dy"] / 72, it["core"], fontsize=it["fs"], ha="left", va="baseline", **it["o"])
        else: prev = ax.annotate(it["core"], xy=(1, y), xycoords=(prev, "data"), xytext=(g, it["dy"]), textcoords="offset points", fontsize=it["fs"], ha="left", va="baseline", annotation_clip=False, **it["o"])
    return total
def sym(letter, sub, **o): return [(letter, o), (sub, dict(o, sub=True))]
def head(xl, xt, ytop, letter, title):                                            # a panel's letter and title, tops level
    ax.text(xl, ytop, letter, fontsize=LS, fontweight="bold", ha="left", va="top"); return ax.text(xt, ytop, title, fontsize=FT, fontweight="bold", ha="left", va="top", linespacing=1.15)
arrow = lambda x0, y0, x1, y1: ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=16, color="0.35", lw=1.3))
CH = 0.28                                                                         # the height of a table cell (A's windows, C's columns)
# ================= A (top left): rates at every confidence
YT1 = FH - 0.12; head(0.1, 0.45, YT1, "A", "Rates, at every confidence")
YBT = YT1 - 0.75; CHA = 0.26; YBB = YBT - (2 * (0.5 + 4 * CHA) + 0.12)   # A no taller than B) the top row's band, top and bottom: A's two windows fill it, B's calls fill it; A's window cells
BY0 = YBB + 0.32; RT = YBT - 0.3; RB = BY0; RH = RT - RB; RW, RP = 0.3, 0.55; RX0 = 2.05   # B's bars' baseline; the ribbons (top, bottom on that baseline, height, width, pitch, left)
for b in range(4):
    xs = RX0 + b * RP
    for s_ in range(200): ax.add_patch(Rectangle((xs, RB + RH * s_ / 200), RW, RH / 200 + (0.004 if s_ < 199 else 0), facecolor=cmaps[b](0.12 + 0.88 * s_ / 200), edgecolor="none"))
    ax.add_patch(Rectangle((xs, RB), RW, RH, facecolor="none", edgecolor="0.3", lw=0.8)); ax.text(xs + RW / 2, RT + 0.06, bc(b), ha="center", va="bottom", fontsize=13.5, color=tcol[b], fontweight="bold")
xr = RX0 + 3 * RP + RW
for yy, lab in ((0, "0"), (0.5, "0.5"), (1, "1")): ax.text(xr + 0.06, RB + RH * yy, lab, ha="left", va="center", fontsize=TS); ax.plot([xr - 0.04, xr], [RB + RH * yy] * 2, color="0.3", lw=0.8)
ax.text(xr + 0.52, RB + RH / 2, "confidence", ha="center", va="center", fontsize=TS, color=GREY, rotation=90)
ZX, ZW = 0.32, 0.62; xbz = RX0 + tb * RP                                         # the two windows' cells (left, width); bc05's ribbon
for k, (c, lab) in enumerate([(900, "confidence ≥ 0.9"), (100, "confidence ≥ 0.1")]):
    cnt = SI[:, tb, c]; vals = 100 * cnt / cnt.sum(); top = YBT - 0.5 + 0.15 - k * (4 * CHA + 0.12 + 0.5)
    for i in range(4):
        yy = top - (i + 1) * CHA; v = vals[i]; own = (i == tb)
        ax.add_patch(Rectangle((ZX, yy), ZW, CHA, facecolor="0.82" if own else reds(min(v, 1.2) / 1.2 * 0.55 + 0.03), edgecolor="0.5", lw=0.5)); ax.add_patch(Rectangle((ZX - 0.15, yy + CHA * 0.15), 0.09, CHA * 0.7, facecolor=col[i], edgecolor="none"))
        ax.text(ZX + ZW / 2, yy + CHA / 2, f"{v:.2f}" if not own else f"{v:.1f}", ha="center", va="center", fontsize=TS)
    ax.text(ZX - 0.15, top + 0.07, lab + f"\n{int(cnt.sum()):,} IVT calls", ha="left", va="bottom", fontsize=TS, fontweight="bold", linespacing=1.15)
    ax.add_patch(Rectangle((xbz - 0.04, RB + RH * c / 1000), RW + 0.08, RH * (1 - c / 1000), facecolor="none", edgecolor="black", lw=1.2, zorder=5))
    ax.plot([ZX + ZW + 0.06, xbz - 0.06], [top - 2 * CHA, RB + RH * (c / 1000 + (1 - c / 1000) / 2)], color="0.45", lw=0.9)
KY = YBB - 0.4; kx = 0.17                                                         # A's key on one row under the top row (in two rows under A, it made A taller than B)
for i in range(4):
    kt = f"from the {bc(i)} IVT"; ax.add_patch(Rectangle((kx, KY - 0.1), 0.09, 0.2, facecolor=col[i], edgecolor="none")); ax.text(kx + 0.16, KY, kt, ha="left", va="center", fontsize=TS, color=tcol[i]); kx += 0.16 + tw(kt, fontsize=TS) + 0.4
bxr = xr + 0.74; ax.plot([bxr, bxr + 0.06, bxr + 0.06, bxr], [RB, RB, RT, RT], color="0.35", lw=1.3)
# ================= B (top right): the proportions, as an input
XBL = 5.75; head(XBL, XBL + 0.35, YT1, "B", "Sample proportions, from all in-panel calls\n(confidence ≥ 0)")
BW, BP = 0.45, 0.75; BHM = YBT - 0.67 - BY0; BX0 = XBL + 0.3; E = n[:, None] * R0   # the tallest bar, with its count, ends under "calls observed", which tops the band
for b in range(4):
    bh = BHM * m[b] / m.max(); xb = BX0 + b * BP; parts = E[:, b].copy(); vis = parts.copy(); vis[[a for a in range(4) if a != b]] *= 8; vis = vis / vis.sum() * bh; yy = BY0
    for a in (3, 2, 1, 0): ax.add_patch(Rectangle((xb, yy), BW, vis[a], facecolor=col[a], edgecolor="white", lw=0.3)); yy += vis[a]
    ax.add_patch(Rectangle((xb, BY0), BW, bh, facecolor="none", edgecolor="black", lw=0.7)); ax.text(xb + BW / 2, BY0 + bh + 0.05, f"{int(m[b]):,}", ha="center", va="bottom", fontsize=TS); ax.text(xb + BW / 2, BY0 - 0.06, bc(b), ha="center", va="top", fontsize=13.5, color=tcol[b], fontweight="bold")
ax.text(BX0 + (3 * BP + BW) / 2, YBT, "calls observed", ha="center", va="top", fontsize=TS, color=GREY)
ya = RB + RH / 2; arrow(bxr + 0.14, ya, XBL + 0.2, ya); ax.text((bxr + 0.14 + XBL + 0.2) / 2, ya + 0.1, "all,\nin full", ha="center", va="bottom", fontsize=TS, color=GREY, linespacing=1.1)
tx = BX0 + 3 * BP + BW + 0.15; arrow(tx, BY0 + BHM / 2, tx + 0.4, BY0 + BHM / 2); PX = tx + 0.52
ax.text(PX, BY0 + BHM + 0.05, "unmixed with the\nno-cutoff rates:", ha="left", va="top", fontsize=TS, color=GREY, linespacing=1.15)
for a in range(4):
    yb = BY0 + BHM - 0.8 - a * 0.4
    rich(PX, yb, sym("p", B[a], color=tcol[a], fontweight="bold") + [(f" = {p[a]:.3f}", dict(color=tcol[a], fontweight="bold"))], ha="left"); ax.text(PX + 1.22, yb, f"({names[a]})", fontsize=TS, ha="left", va="baseline", color=tcol[a])
# ================= C (bottom left): the derivation for bc05 at two cutoffs, stacked
YT2 = KY - 0.55; head(0.1, 0.45, YT2, "C", "Predicted precision for a barcode, from\nproportions and rates above c")
X1, X2, X3 = 0.8, 1.92, 3.2; CW, CHC = 0.62, 0.3
def column(xc, y0, vals, fmt, faces, bold=False):
    for i in range(4):
        yy = y0 - (i + 1) * CHC; ax.add_patch(Rectangle((xc - CW / 2, yy), CW, CHC, facecolor=faces[i], edgecolor="0.5", lw=0.6)); ax.add_patch(Rectangle((xc - CW / 2 - 0.15, yy + CHC * 0.15), 0.09, CHC * 0.7, facecolor=col[i], edgecolor="none"))
        ax.text(xc, yy + CHC / 2, fmt(vals[i], i), ha="center", va="center", fontsize=TS, fontweight="bold" if bold else "normal")
def header(xc, y0, lines):                                                       # lines top to bottom: a string (TS pt, mathtext allowed) or rich pieces (EQ pt); stacked up from the cells' top
    yb = y0 + 0.1
    for ln in reversed(lines):
        if isinstance(ln, str): ax.text(xc, yb, ln, ha="center", va="baseline", fontsize=TS); yb += 0.23
        else: rich(xc, yb, ln); yb += 0.28
CUTS = [(qp, f"published 99% threshold, c = {qp/1000:.2f}"), (q[tb], f"IVT-normalised cutoff, c = {q[tb]/1000:.3f}")]
CASE0 = YT2 - 0.75; CASE = 3.1                                                    # the first case's top, the pitch between the two
for k, (c, lab) in enumerate(CUTS):
    top = CASE0 - k * CASE; r = Rin[:, tb, c]; e = 100 * p * r; tot = e.sum(); prec = 100 * e[tb] / tot; ach = 100 * cumS[tb, tb, c] / cumS[:, tb, c].sum()
    ax.text(0.15, top, lab, fontsize=FT, fontweight="bold", va="top", color="0.15")
    y0 = top - 1.1; mid = y0 - 2 * CHC                                          # the cells' top and middle
    column(X1, y0, p, lambda v, i: f"{v:.3f}", ["white"] * 4); header(X1, y0, [sym("p", "a", fontstyle="italic"), "(from B)"])
    ax.text((X1 + CW / 2 + X2 - CW / 2 - 0.15) / 2, mid, "×", fontsize=18, ha="center", va="center", color="0.3")   # midway between the cells and the next swatches
    column(X2, y0, r, lambda v, i: (f"{100*v:.2f}%" if i != tb else f"{100*v:.1f}%"), ["0.85" if i == tb else reds(min(100 * v, 1.2) / 1.2 * 0.55 + 0.03) for i, v in enumerate(r)])
    header(X2, y0, [[("$r(a{\\to}5,\\,c)$", {})], "(from A)"])
    ax.text((X2 + CW / 2 + X3 - CW / 2 - 0.15) / 2, mid, "=", fontsize=18, ha="center", va="center", color="0.3")
    column(X3, y0, e, lambda v, i: (f"{v:.3f}" if i != tb else f"{v:.2f}"), ["0.85" if i == tb else "#FBE9E2" for i in range(4)], bold=True)
    header(X3, y0, [sym("e", "a→5", fontstyle="italic") + [("(", {}), ("c", dict(fontstyle="italic")), (")", {})], [("= ", {})] + sym("p", "a", fontstyle="italic") + [(" × r", {})], "% of all calls"])
    # the working, read down: prec5 with (c = ...) beneath it, over the fraction; the fraction and the result each after an "=" in one column
    den = []
    for a in range(4): den += [(f"{e[a]:.3f}" if a != tb else f"{e[a]:.2f}", dict(color=tcol[a]))] + ([(" + ", {})] if a < 3 else [])
    wden = tw("".join(t for t, _ in den), fontsize=TS, fontweight="bold"); XEQ = X3 + 0.5 + 0.35; XF0 = XEQ + 0.22; XF1 = XF0 + wden + 0.1; XFC = (XF0 + XF1) / 2
    ax.text(XEQ, mid, "=", ha="left", va="center", fontsize=FT, fontweight="bold", color="0.15"); ax.plot([XF0, XF1], [mid, mid], color="black", lw=1.2)
    ax.text(XFC, mid + 0.07, f"{e[tb]:.2f}", ha="center", va="bottom", fontsize=TS, fontweight="bold", color=tcol[tb]); rich(XFC, mid - 0.25, den, size=TS, fontweight="bold")
    ax.text(XFC, mid + 0.52, f"(c = {c/1000:.3f})", ha="center", va="baseline", fontsize=13.5, fontweight="bold"); rich(XFC, mid + 0.8, sym("precision", "5", fontweight="bold"))
    ax.text(XEQ, mid - 0.68, f"=  {prec/100:.4f}  =  {prec:.2f}%", ha="left", va="center", fontsize=FT, fontweight="bold", color="0.15")
    ML = f"measured from ground truth: {ach:.2f}%"; ax.text(XEQ, mid - 0.98, ML, ha="left", va="center", fontsize=TS, color=GREY)
    print(f"C case {k}: '=' at {XEQ:.2f}, fraction {XF0:.2f} to {XF1:.2f} in; measured line to {XEQ + tw(ML, fontsize=TS):.2f}")
CBOT = CASE0 - CASE - 1.1 - 2 * CHC - 0.98 - 0.15                                        # C's lowest line
# ================= D (bottom right): the selection
XDL = 7.35; head(XDL, XDL + 0.35, YT2, "D", "Chosen cutoffs: the lowest c at which\nthe prediction reaches the target")
SX0, SW, SH, SG = XDL + 0.62, 2.6, 0.22, 0.1                                      # the strips: left, width, height, gap
VX1 = SX0 + SW + 0.12; VX2 = VX1 + 0.82                                           # the predicted and achieved columns (left edges)
ax.text(XDL + 0.12, YT2 - 0.72, "the part of each ribbon kept at the chosen\ncutoff (confidence ≥ c)", ha="left", va="top", fontsize=TS, color=GREY, linespacing=1.15)
ST = YT2 - 1.55                                                                   # the strips' top
ax.text(VX1, ST + 0.08, "predicted", ha="left", va="bottom", fontsize=TS, color=GREY); ax.text(VX2, ST + 0.08, "achieved", ha="left", va="bottom", fontsize=TS, color=GREY)
for k, b in enumerate(sorted(range(4), key=lambda b: q[b])):                      # top to bottom by cutoff (as the original, which stacks them bottom-up from the highest)
    c = q[b]; yy = ST - (k + 1) * SH - k * SG
    for s_ in range(200):
        if s_ / 200 >= c / 1000: ax.add_patch(Rectangle((SX0 + SW * s_ / 200, yy), SW / 200 + (0.004 if s_ < 199 else 0), SH, facecolor=cmaps[b](0.12 + 0.88 * s_ / 200), edgecolor="none"))
    ax.add_patch(Rectangle((SX0, yy), SW, SH, facecolor="none", edgecolor="0.6", lw=0.6, ls=":")); ax.add_patch(Rectangle((SX0 + SW * c / 1000, yy), SW * (1 - c / 1000), SH, facecolor="none", edgecolor="black", lw=1.1, zorder=5))
    ax.text(SX0 - 0.08, yy + SH / 2, bc(b), ha="right", va="center", fontsize=13.5, color=tcol[b], fontweight="bold")
    if c > 0: ax.text(SX0 + SW * c / 1000 - 0.05, yy + SH / 2, f"c = {c/1000:.3f}", ha="right", va="center", fontsize=TS)
    ax.text(VX1, yy + SH / 2, f"{P[b][c]:.2f}%", ha="left", va="center", fontsize=TS); ax.text(VX2, yy + SH / 2, f"{ev['precision'][b]:.2f}%", ha="left", va="center", fontsize=TS)
DX0, DW, DH = XDL + 0.95, FW - 0.2 - (XDL + 0.95), 2.55; DY0 = ST - 4 * SH - 3 * SG - 0.45 - DH   # the curves' axes (inches)
ax3 = fig.add_axes([DX0 / FW, DY0 / FH, DW / FW, DH / FH]); kk = 990
for b in range(4):
    ax3.plot(x[:kk], P[b][:kk], color=col[b], lw=2.0); ax3.scatter([q[b] / 1000], [P[b][q[b]]], marker="o", color=col[b], s=55, edgecolor="black", lw=0.9, zorder=5)
ax3.axhline(T, color="0.3", ls=":", lw=1.3); ax3.text(0.985, T - 0.08, "99% target", fontsize=TS, color=GREY, ha="right", va="top"); ax3.set_ylim(94.5, 100.2); ax3.set_xlim(0, 1)
ax3.set_xlabel("confidence cutoff c"); ax3.set_ylabel("predicted precision (%)")
ax3.legend(handles=[Line2D([], [], color=col[b], lw=2.0, label=bc(b)) for b in range(4)], loc="lower right", ncol=2, columnspacing=0.8, handlelength=1.4, title="called barcode")
# ---- crop the canvas to just below the lowest content (the overlay keeps its inch scale; the curves' axes keep their place)
fig.canvas.draw(); ylow = min(CBOT, ax3.get_tightbbox(r_).y0 / fig.dpi) - 0.15
fig.set_size_inches(FW, FH - ylow); ax.set_ylim(ylow, FH); ax3.set_position([DX0 / FW, (DY0 - ylow) / (FH - ylow), DW / FW, DH / (FH - ylow)])
print(f"canvas {FW} x {FH - ylow:.2f} in; D's curves {DW:.2f} x {DH} in from x {DX0:.2f}")
out = os.path.join(mm.OUT, "FigS07_precision_targeting.png"); fig.savefig(out, dpi=300, bbox_inches="tight"); fig.savefig(out[:-4] + ".pdf", bbox_inches="tight"); print("wrote", os.path.basename(out))
