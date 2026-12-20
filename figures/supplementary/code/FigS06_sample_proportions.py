"""Supplementary Figure 6, "How the sample proportions are obtained from the calls, shown for WDX4, run 1"."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mm_common as mm, mm_calib as mc; os.makedirs(mm.OUT, exist_ok=True)
plt = mm.style()
TS, FT, EQ = 13, 15, 16                                                           # smallest text, titles, and text carrying subscripts (pt)
plt.rcParams.update({"font.family": "Arial", "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial", "mathtext.cal": "Arial",
                     "font.size": TS})
from matplotlib.patches import Rectangle
W = os.path.dirname(os.path.abspath(__file__))
# ---- data, as w110_concept_unmixing_prop.py
cubes = mm.load_cubes(); D = mc.Data(cubes, "WDX4"); fc = "FC1"; C = D.I[fc]; K = C.sum(2); R = K / K.sum(1)[:, None]; m = D.species_calls(fc).sum(1); n = np.linalg.solve(R.T, m); p = n / n.sum()        # per in-panel call
names = [mm.SPECIES_COMMON[mm.SPECIES_AT[fc][a]] for a in range(4)]; col = [mm.SPECIES_COL[s] for s in names]; TXT = [mm.SPECIES_TEXT_NOV21[s] for s in names]
assert not mm.SPECIES_OLD, "the re-laid-out figure is drawn in the 21 November colours only"
B = [str(b) for b in mm.WDX_BC]; focus = 2; bc = lambda a: f"bc0{B[a]}"
rbold = lambda a, b: f"$\\mathbf{{r({B[a]}{{\\to}}{B[b]})}}$"; rsym = lambda a, b: f"$r({B[a]}{{\\to}}{B[b]})$"
# ---- canvas (inches)
FW, FH = 12.4, 10.6
fig = plt.figure(figsize=(FW, FH), dpi=300); ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off(); ax.set_xlim(0, FW); ax.set_ylim(0, FH); ax.patch.set_alpha(0)
r_ = fig.canvas.get_renderer()
def tw(s, **kw):                                                                  # a text's width as drawn (inches)
    t = ax.text(0, 0, s, **kw); w = t.get_window_extent(renderer=r_).width / fig.dpi; t.remove(); return w
SP, BEAR, KERN = 0.278, 0.07, 0.04                                                 # Arial's space and an allowance for side bearings, in ems
def rich(x, y, pieces, ha="center", size=EQ, **kw):
    """One line of text pieces side by side on a common baseline y (inches). A piece is (text, options): sub=True draws it as a
    subscript (TS pt, lowered by 0.22 of the line's size); the other options (color, fontweight, fontstyle) go to ax.text. Each piece
    is placed at draw time against the drawn right edge of the one before (matplotlib's own way of chaining texts), so the spacing
    holds in every output; matplotlib leaves a text's outer spaces out of its extent, so they become offsets (SP an em each, plus
    BEAR for the bearings; KERN where pieces join without a space). The total width is measured only to centre the line."""
    items = []
    for txt, o in pieces:
        o = dict(kw, **o); sub = o.pop("sub", False); core = txt.strip(" ")
        items.append(dict(core=core, fs=TS if sub else size, dy=-0.22 * size if sub else 0.0, lead=len(txt) - len(txt.lstrip(" ")), trail=len(txt) - len(txt.rstrip(" ")), o=o))
    gaps = [0.0]
    for p0, p1 in zip(items, items[1:]):
        nsp = p0["trail"] + p1["lead"]; gaps.append((nsp * SP + BEAR) * size if nsp else KERN * size)   # points
    total = sum(tw(it["core"], fontsize=it["fs"], **it["o"]) for it in items) + sum(gaps) / 72
    x0 = {"center": x - total / 2, "right": x - total, "left": x}[ha]
    prev = None
    for it, g in zip(items, gaps):
        if prev is None: prev = ax.text(x0, y + it["dy"] / 72, it["core"], fontsize=it["fs"], ha="left", va="baseline", **it["o"])
        else: prev = ax.annotate(it["core"], xy=(1, y), xycoords=(prev, "data"), xytext=(g, it["dy"]), textcoords="offset points", fontsize=it["fs"], ha="left", va="baseline", annotation_clip=False, **it["o"])
    return total
def sym(letter, a, **o):                                                          # n3, p5 ...: the letter and its subscript
    return [(letter, o), (B[a], dict(o, sub=True))]
CAP = 0.36 * EQ / 72                                                              # half a capital's height at EQ pt: a baseline this far below a centre centres the line
# ---- columns: the samples' labels and boxes (left), the calls' bars and labels (right)
WS = WB = 1.1; GAP, HS, HC = 0.16, 3.0, 0.32                                     # box and bar width; gap between, the share of the height drawn proportional, the fixed part
WLAB = max(tw(f"({s})", fontsize=TS) for s in names); XS = 0.15 + WLAB + 0.15     # the boxes' left edge, the labels right-aligned 0.15 in before it
CL = lambda b: f"calls to {bc(b)} = {int(m[b]):,}"
WR = max(max(tw(CL(b), fontsize=13.5, fontweight="bold") for b in range(4)), max(tw(f"({s} in run 1)", fontsize=TS) for s in names))
COMPACT = os.environ.get("S6_WIDE") != "1"
if COMPACT:                                                                       # the canvas as wide as the columns and the flows between them need
    LF = 3.2; XB = XS + WS + LF; XR = XB + WB + 0.15; FW = XR + WR + 0.12; fig.set_size_inches(FW, FH); ax.set_xlim(0, FW)
else: XR = FW - 0.12 - WR; XB = XR - 0.15 - WB                                    # the bars' labels end 0.12 in inside the canvas
XM = (XS + WS + XB) / 2                                                           # the middle of the flows
# ---- headers, tops aligned
YT = FH - 0.15; HK = dict(va="top", fontsize=FT, fontweight="bold", linespacing=1.15)
below = lambda t, d: ax.transData.inverted().transform((0, t.get_window_extent(renderer=r_).y0))[1] - d   # d in below a text's bottom
if COMPACT:
    lft = ax.text(XS - 0.15 - WLAB, YT, "Samples, named by\nbarcode in-panel reads\nof each (unknown)", ha="left", **HK)
    mid = ax.text(XM, YT, "Transfer rates between\nbarcodes at no cutoff,\nfrom the IVT reads (known)", ha="center", **HK); fig.canvas.draw()
    dfn = ax.text(XM, below(mid, 0.1), "$r(a{\\to}b)$ = of the in-panel reads\ncarrying barcode a, the share\ncalled barcode b", ha="center", va="top", fontsize=TS, linespacing=1.25)
else:
    lft = ax.text(XS - 0.15 - WLAB, YT, "Samples, named by barcode\nin-panel reads of each\n(unknown)", ha="left", **HK)
    mid = ax.text(XM, YT, "Transfer rates between barcodes\nat no cutoff, from the IVT reads (known)", ha="center", **HK); fig.canvas.draw()
    dfn = ax.text(XM, below(mid, 0.1), "$r(a{\\to}b)$ = of the in-panel reads carrying barcode a,\nthe share called barcode b", ha="center", va="top", fontsize=TS, linespacing=1.25)
rgt = ax.text(XB, YT, "Calls observed\n(known)" if COMPACT else "Calls observed (known)", ha="left", **HK)   # "(known)" under "Calls observed"
if COMPACT: fig.canvas.draw(); YS = below(lft if lft.get_window_extent(renderer=r_).y0 < rgt.get_window_extent(renderer=r_).y0 else rgt, 0.3)   # the stacks' top below the outer headers only; the middle header and its definition hang between the columns, above the flows
else: fig.canvas.draw(); YS = ax.transData.inverted().transform((0, min(dfn.get_window_extent(renderer=r_).y0, lft.get_window_extent(renderer=r_).y0)))[1] - 0.3    # the stacks' top, below the lower of the left and middle headers
# ---- the samples (unknown), stacked
y = YS; ys = []
for a in range(4):
    h = HS * n[a] / n.sum() + HC; y -= h; ys.append(y + h / 2)
    ax.add_patch(Rectangle((XS, y), WS, h, facecolor=col[a], edgecolor="black", lw=1.0, ls="--", alpha=0.55))
    rich(XS + WS / 2, y + h / 2 - CAP, sym("n", a, fontstyle="italic") + [(" = ?", dict(fontweight="bold"))])
    ax.text(XS - 0.15, y + h / 2, f"{bc(a)}\n({names[a]})", ha="right", va="center", fontsize=TS, color=TXT[a], linespacing=1.15)
    y -= GAP
# ---- the calls (known), stacked, each bar split by where its calls came from (leaks drawn eight times wider)
y = YS; segs = {}
for b in range(4):
    h = HS * m[b] / m.sum() + HC; y -= h
    parts = np.array([n[a] * R[a, b] for a in range(4)]); vis = parts.copy(); vis[[a for a in range(4) if a != b]] *= 8; vis = vis / vis.sum() * h; y0 = y
    for a in reversed(range(4)):
        ax.add_patch(Rectangle((XB, y0), WB, vis[a], facecolor=col[a], edgecolor="white", lw=0.4)); segs[(a, b)] = y0 + vis[a] / 2; y0 += vis[a]
    ax.add_patch(Rectangle((XB, y), WB, h, facecolor="none", edgecolor="black", lw=1.0))
    ax.text(XR, y + h / 2 + 0.03, CL(b), ha="left", va="bottom", fontsize=13.5, fontweight="bold"); ax.text(XR, y + h / 2 - 0.03, f"({names[b]} in run 1)", ha="left", va="top", fontsize=TS, color="0.35")
    y -= GAP
YSB = y + GAP                                                                     # the stacks' bottom (the bars', whose heights the boxes' nearly match)
# ---- the flows: bc05's four in colour and labelled, the others grey
for a in range(4):
    for b in range(4):
        r = R[a, b]; lw = 0.6 + 7.0 * r if a == b else 0.5 + 60 * r
        if b == focus: ax.annotate("", xy=(XB, segs[(a, b)]), xytext=(XS + WS, ys[a]), arrowprops=dict(arrowstyle="-", color=col[a], lw=lw, alpha=0.95, shrinkA=0, shrinkB=0), zorder=4)
        else: ax.annotate("", xy=(XB, segs[(a, b)]), xytext=(XS + WS, ys[a]), arrowprops=dict(arrowstyle="-", color="0.72", lw=lw, alpha=0.5, shrinkA=0, shrinkB=0), zorder=1)
        if b == focus:
            lab = f"{rbold(a, b)} = {100 * r:.2f}%" if a != b else f"{rbold(a, b)} = {100 * r:.1f}%"; LK = dict(fontsize=TS, color=TXT[a], fontweight="bold", ha="center", va="bottom", bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.85), zorder=6)
            if COMPACT:   # on the shorter flows the lines are steep (to 31 degrees): each label runs along its own line, just above it, bc04's just below (above, it would touch bc04's own thick flow); backed in opaque white (the overlay's inches are square, so the angle is the drawn one)
                t = {0: 0.45, 1: 0.3, 2: 0.66, 3: 0.5}[a]; side = -1 if a == 1 else 1; x0_, y0_, x1_, y1_ = XS + WS, ys[a], XB, segs[(a, b)]; th = np.arctan2(y1_ - y0_, x1_ - x0_); off = 0.07 * side
                LK.update(va="bottom" if side > 0 else "top", bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=1.0))
                ax.text(x0_ + t * (x1_ - x0_) - off * np.sin(th), y0_ + t * (y1_ - y0_) + off * np.cos(th), lab, rotation=np.degrees(th), rotation_mode="anchor", **LK)
            else:
                t = {0: 0.58, 1: 0.50, 2: 0.72, 3: 0.60}[a]; px = (XS + WS) * (1 - t) + XB * t; py = ys[a] * (1 - t) + segs[(a, b)] * t
                ax.text(px, py + {0: 0.25, 1: 0.1, 2: 0.1, 3: 0.1}[a], lab, **LK)
if COMPACT:   # the middle header's definition must stay clear of the flows beneath it: the highest flow (with its half-width) across the definition's width
    fig.canvas.draw(); bb = dfn.get_window_extent(renderer=r_); (dx0, dy0), (dx1, _) = ax.transData.inverted().transform([(bb.x0, bb.y0), (bb.x1, bb.y1)]); xs_ = np.linspace(dx0, dx1, 50)
    top = max(np.interp(xs_, [XS + WS, XB], [ys[a], segs[(a, b)]]).max() + (0.6 + 7.0 * R[a, b] if a == b else 0.5 + 60 * R[a, b]) / 144 for a in range(4) for b in range(4))
    print(f"definition's bottom {dy0:.2f} in, the highest flow beneath it {top:.2f} in: clearance {dy0 - top:.2f} in"); assert dy0 - top > 0.12, "the definition runs into the flows"
# ---- the four equations (bc05's traced in colour, bold), the closing sentence and the proportions
def eq(b, coloured):
    k, wt = ("black", "bold") if coloured else ("0.62", "normal"); out = [(f"calls to {bc(b)}  =  ", dict(color=k, fontweight=wt))]
    for a in range(4):
        if a: out.append(("  +  ", dict(color=k, fontweight=wt)))
        if coloured: out += sym("n", a, color=TXT[a], fontweight="bold") + [("·", dict(color=TXT[a], fontweight="bold")), (rbold(a, b), dict(color=TXT[a]))]
        else: out += sym("n", a, color="0.62", fontstyle="italic") + [("·", dict(color="0.62")), (rsym(a, b), dict(color="0.62"))]
    return out
ye = YSB - 0.55; LE = 0.42                                                       # first equation's baseline, line pitch
rich(FW / 2, ye, eq(focus, True))
for k, b in enumerate([i for i in range(4) if i != focus]): rich(FW / 2, ye - (k + 1) * LE, eq(b, False))
ys_ = ye - 3 * LE - 0.55; LS_ = 0.34                                             # the sentence's first baseline, its line pitch
nn = lambda a: sym("n", a, fontstyle="italic")
WL1 = rich(FW / 2, ys_, [("With four equations and only four unknowns, the in-panel reads ", {})] + nn(0) + [(", ", {})] + nn(1) + [(", ", {})] + nn(2) + [(" and ", {})] + nn(3))
rich(FW / 2, ys_ - LS_, [("of the samples carrying the four barcodes can be solved by substitution.", {})])
rich(FW / 2, ys_ - 2 * LS_, [("Only their proportions are used for IVT normalisation:", {})])
pl = [("p = n / Σn :   ", dict(fontweight="bold"))]
for a in range(4): pl += sym("p", a, color=TXT[a], fontweight="bold") + [(f" = {p[a]:.3f}", dict(color=TXT[a], fontweight="bold"))] + ([(",    ", dict(fontweight="bold"))] if a < 3 else [])
yp = ys_ - 2 * LS_ - 0.5; rich(FW / 2, yp, pl)
assert WL1 < FW - 0.3, f"the closing sentence ({WL1:.2f} in) is too wide for the canvas ({FW:.2f} in)"   # the widest line below the flows
YB = yp - 0.2; fig.set_size_inches(FW, FH - YB); ax.set_ylim(YB, FH)              # the canvas ends 0.2 in below the last baseline (the overlay keeps its inch scale)
print(f"boxes from {XS:.2f} in, bars from {XB:.2f} in, labels end {XR + WR:.2f}; stacks {YS:.2f} to {YSB:.2f} in; canvas {FW} x {FH - YB:.2f} in")
print("calls:", [int(v) for v in m], "proportions:", [round(float(v), 3) for v in p], "rates into bc05 (%):", [round(100 * float(R[a, focus]), 2) for a in range(4)])
out = os.path.join(mm.OUT, "FigS06_sample_proportions" + ("" if COMPACT else "_wide") + ".png"); fig.savefig(out, dpi=300, bbox_inches="tight"); fig.savefig(out[:-4] + ".pdf", bbox_inches="tight"); print("wrote", os.path.basename(out))
