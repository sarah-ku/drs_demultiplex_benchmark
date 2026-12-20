"""Supplementary Figure 5, "How the barcode transfer rates are measured on the IVT reads, shown for WDX4, run 1"."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mm_common as mm, mm_calib as mc; os.makedirs(mm.OUT, exist_ok=True)
plt = mm.style()
TS, FT = 13, 15                                                                   # smallest text and titles (pt)
PRE22 = os.environ.get("S5_PRE22NOV") == "1"; LS = 17
plt.rcParams.update({"font.family": "Arial", "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial", "mathtext.cal": "Arial",
                     "font.size": TS, "xtick.labelsize": TS, "ytick.labelsize": TS, "axes.labelsize": TS, "legend.fontsize": TS})
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap, to_rgb
W = os.path.dirname(os.path.abspath(__file__))
# ---- data, as w109_concept_rate_matrix_prop.py
cubes = mm.load_cubes(); D = mc.Data(cubes, "WDX4"); fc = "FC1"; C = D.I[fc]; nI = D.nI[fc]; K = C.sum(2); una = nI - K.sum(1); Kin = K.sum(1); R = K / Kin[:, None]; Rc = mm.suf(C) / Kin[:, None, None]
names = [mm.SPECIES_COMMON[mm.SPECIES_AT[fc][a]] for a in range(4)]; col = [mm.SPECIES_COL[s] for s in names]; TXT = [mm.SPECIES_TEXT_NOV21[s] for s in names]
assert not mm.SPECIES_OLD, "the re-laid-out figure is drawn in the 21 November colours only"
B = [str(b) for b in mm.WDX_BC]; reds = plt.cm.Reds; ta, tb = 3, 2
WR = LinearSegmentedColormap.from_list("white_red", [(1, 1, 1), reds(0.78)[:3]])   # the errors from white straight to red (pale pinks between), not through Reds' oranges; its red is Reds' old top (2% and above)
def err(v): return reds(min(v, 2.0) / 2.0 * 0.75 + 0.03) if PRE22 else WR(min(v, 2.0) / 2.0)
def ink(c, v):
    if PRE22: return "white" if v > 1.2 else "black"
    r, g, b = ((x / 12.92) if x <= 0.04045 else ((x + 0.055) / 1.055) ** 2.4 for x in to_rgb(c)); return "white" if 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.179 else "black"
bc = lambda a: f"bc0{B[a]}"; rsym = lambda a, b: f"$\\mathbf{{r({B[a]}{{\\to}}{B[b]})}}$"
# ---- layout (inches)
DY = 0 if PRE22 else 0.2   # C's plots 0.2 in shorter and the canvas with them (all else keeps its place from the top)
DT = 0 if PRE22 else 0.25   # A's and B's titles (one line each) 0.25 in lower, the canvas trimmed above by as much
FW, FH = 12.4, 9.8 - DY - DT
TT = 1.55 - DT                                                                    # the titles' top above the tables' top
fig = plt.figure(figsize=(FW, FH)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off(); ax.set_xlim(0, FW); ax.set_ylim(DY, FH + DY); ax.patch.set_alpha(0)
cw, ch, T = (0.78, 0.72, 8.3) if PRE22 else (0.68, 0.68, 8.3 - 4 * (0.72 - 0.68))
XA, XB = 2.2, 8.45                                                                # left edges of A's and B's cells
def tw(s, **kw):                                                                  # a text's width as drawn (inches)
    t = ax.text(0, 0, s, **kw); w = t.get_window_extent(renderer=fig.canvas.get_renderer()).width / fig.dpi; t.remove(); return w
NA = "not\nassigned\n(set aside)"
WNA = None if PRE22 else tw(NA, fontsize=TS, linespacing=1.1)
NUDGE = 0 if PRE22 else max(0.0, 0.08 - (cw - tw(bc(3), fontsize=14) / 2 - WNA / 2))   # "(set aside)" kept 0.08 in clear of bc07's header (the cells are narrower)
def face(i, j, coloured):
    if j == i: return "0.82"
    if j == 4: return "0.94"
    return err(100 * R[i, j]) if coloured else "white"
def table(x0, ncol, values, fmt, coloured, title):
    if title is not None: ax.text(x0 - 0.42 if PRE22 else x0, T + TT, title, ha="left", va="top", fontsize=FT, fontweight="bold", linespacing=1.15)
    for j in range(ncol):
        ax.text(x0 + (j + 0.5) * cw + (NUDGE if j == 4 else 0), T + 0.08, bc(j) if j < 4 else NA, ha="center", va="bottom", fontsize=14 if j < 4 else TS, color=TXT[j] if j < 4 else "0.35", linespacing=1.1)
    ax.text(x0 + 2 * cw, T + 0.58, "called barcode", ha="center", va="bottom", fontsize=14, color="0.25")
    for i in range(4):
        ax.add_patch(Rectangle((x0 - 0.32, T - (i + 1) * ch + 0.1), 0.15, ch - 0.2, facecolor=col[i], edgecolor="none"))
        for j in range(ncol):
            v = values[i, j]
            ax.add_patch(Rectangle((x0 + j * cw, T - (i + 1) * ch), cw, ch, facecolor=face(i, j, coloured), edgecolor="0.5", lw=0.6))
            ax.text(x0 + (j + 0.5) * cw, T - (i + 0.5) * ch, fmt(v, i, j), ha="center", va="center", fontsize=TS, color=ink(face(i, j, coloured), 100 * R[i, j]) if (coloured and j not in (i, 4)) else "black")
# A: counts, with the row labels, the rows' in-panel totals and the worked cell outlined
table(XA, 5, np.column_stack([K, una]), lambda v, i, j: f"{int(v):,}", False, "A   Counts of each IVT's calls" if PRE22 else "Counts of each IVT's calls")
YLAB = ax.text(0.25, T - 2 * ch, "true barcode (the IVT's)", ha="center", va="center", fontsize=14, color="0.25", rotation=90)
r_ = fig.canvas.get_renderer(); _t = ax.text(0, 0, f"= {int(Kin.max()):,}", fontsize=TS); wtot = _t.get_window_extent(renderer=r_).width / fig.dpi; _t.remove()
XT = (XA + 5 * cw + 0.1) if PRE22 else max(XA + 5 * cw + 0.1, XA + 4.5 * cw + NUDGE + WNA / 2 + 0.08 + tw("in-panel", fontsize=TS) / 2 - wtot / 2)
for i in range(4):
    ax.text(XA - 0.42, T - (i + 0.5) * ch, f"{bc(i)} IVT\n({names[i]})\n{int(nI[i]):,} reads", ha="right", va="center", fontsize=13.5, color=TXT[i], linespacing=1.1)
    ax.text(XT, T - (i + 0.5) * ch, f"= {int(Kin[i]):,}", ha="left", va="center", fontsize=TS, color="0.3")
ax.add_patch(Rectangle((XA + tb * cw, T - (ta + 1) * ch), cw, ch, facecolor="none", edgecolor="black", lw=2.0, zorder=5))
ax.text(XT + wtot / 2, T + 0.08, "in-panel\ncalls", ha="center", va="bottom", fontsize=TS, color="0.35", linespacing=1.1)
# B: the rates (no row labels: the rows are A's), bc05's column outlined
table(XB, 4, 100 * R, lambda v, i, j: (f"{v:.1f}" if j == i else f"{v:.2f}"), True, "B   Transfer rates r(a→b),\n      per in-panel call" if PRE22 else None)   # B's title drawn after the column (below), on one line
ax.add_patch(Rectangle((XB + tb * cw, T - 4 * ch), cw, 4 * ch, facecolor="none", edgecolor="black", lw=2.0, zorder=5))
ya = T - 2 * ch; xa0, xa1 = (7.15, 7.85) if PRE22 else ((XT + wtot + XB - 0.32) / 2 - 0.35, (XT + wtot + XB - 0.32) / 2 + 0.35)   # centred between A's totals and B's swatches
ax.add_patch(FancyArrowPatch((xa0, ya), (xa1, ya), arrowstyle="-|>", mutation_scale=16, color="0.3", lw=1.2)); ax.text((xa0 + xa1) / 2, ya + 0.1, "÷ in-panel\ncalls", ha="center", va="bottom", fontsize=TS, fontweight="bold", linespacing=1.1)
# the worked example under A, on two lines
yl = T - 4 * ch
if PRE22:
    ax.text(XA + 2.5 * cw, yl - 0.15, f"Transfer rate {rsym(ta, tb)}  =  {int(K[ta, tb]):,} reads carrying {bc(ta)} called {bc(tb)}", ha="center", va="top", fontsize=TS, color=TXT[ta], fontweight="bold")
    ax.text(XA + 2.5 * cw, yl - 0.45, f"÷  {int(Kin[ta]):,} in-panel calls of {bc(ta)} IVT reads  =  {100 * R[ta, tb]:.2f}%", ha="center", va="top", fontsize=TS, color=TXT[ta], fontweight="bold")
else:   # one line, the rate as a fraction (the reads over the in-panel calls, a rule between)
    EK = dict(fontsize=TS, color=TXT[ta], fontweight="bold")
    lhs, num, den, rhs = f"Transfer rate {rsym(ta, tb)}  =", f"{int(K[ta, tb]):,} reads carrying {bc(ta)} called {bc(tb)}", f"{int(Kin[ta]):,} in-panel calls of {bc(ta)} IVT reads", f"=  {100 * R[ta, tb]:.2f}%"
    wl, wn, wd, wr = (tw(s, **EK) for s in (lhs, num, den, rhs)); G, OV = 0.12, 0.04; WF = max(wn, wd) + 2 * OV; WE = wl + G + WF + G + wr
    _t = ax.text(0, 0, num, **EK); HN = _t.get_window_extent(renderer=r_).height / fig.dpi; _t.remove()
    EX0 = XA + 2.5 * cw - WE / 2; YBAR = yl - 0.15 - HN - 0.05                 # centred under A's cells
    ax.text(EX0, YBAR, lhs, ha="left", va="center", **EK); XF = EX0 + wl + G
    ax.plot([XF, XF + WF], [YBAR, YBAR], color=TXT[ta], lw=1.3, solid_capstyle="butt")
    ax.text(XF + WF / 2, YBAR + 0.05, num, ha="center", va="bottom", **EK); ax.text(XF + WF / 2, YBAR - 0.05, den, ha="center", va="top", **EK)
    ax.text(XF + WF + G, YBAR, rhs, ha="left", va="center", **EK)
    print(f"worked example: x {EX0:.2f} to {EX0 + WE:.2f} in, rule at y {YBAR:.2f}; A's left label at {YLAB.get_window_extent(renderer=r_).x0 / fig.dpi:.2f}")
# bc05's column pulled out, each rate in words
def blurb(a, v, new=not PRE22):                                                  # the sentence beside each pulled-out cell
    head = f"{rsym(a, tb)} = " + (f"{v:.2f}%" if a != tb else f"{v:.1f}%")
    return head + (f" of the in-panel\nreads carrying {bc(a)} ({names[a]}),\nthe share called {bc(tb)}" if new else f":\nof the in-panel reads carrying\n{bc(a)} ({names[a]}), the share called {bc(tb)}")   # rewrapped, no colon
xc = 7.55; xcol = XB + (tb + 0.5) * cw; ytop = 4.8 if PRE22 else 4.7; pitch, hh = (0.74, 0.62) if PRE22 else (cw + 0.16, cw)
FREED = 0 if PRE22 else (max(tw(blurb(a, 100 * R[a, tb], False), fontsize=TS, linespacing=1.15) for a in range(4)) - max(tw(blurb(a, 100 * R[a, tb]), fontsize=TS, linespacing=1.15) for a in range(4)))
if not PRE22: xc = XB   # the column moved right into the width the rewrapping frees, its cells under B's first column, its swatches under B's
SHIFT = xc - 7.55; print(f"rewrapping frees {FREED:.2f} in; column moved right {SHIFT:.2f} in")
ax.plot([xcol, xcol, xc + cw / 2, xc + cw / 2], [yl - 0.003, 5.0, 5.0, ytop + 0.003], color="0.4", lw=0.8); ax.text(*(((xcol + xc + cw / 2) / 2, 5.04) if PRE22 else (xcol - 0.1, 5.04)), "the column of bc05", ha="center" if PRE22 else "right", va="bottom", fontsize=TS, color="0.3")   # left of the drop from B, which it would otherwise cross
for k, a in enumerate(range(4)):
    yy = ytop - k * pitch - hh; v = 100 * R[a, tb]; fcol = "0.82" if a == tb else err(v)
    ax.add_patch(Rectangle((xc, yy), cw, hh, facecolor=fcol, edgecolor="0.5", lw=0.6)); ax.text(xc + cw / 2, yy + hh / 2, (f"{v:.2f}" if a != tb else f"{v:.1f}"), ha="center", va="center", fontsize=TS, color=ink(fcol, v) if a != tb else "black")
    ax.add_patch(Rectangle((xc - (0.3 if PRE22 else 0.32), yy + 0.1), 0.15, hh - 0.2, facecolor=col[a], edgecolor="none"))
    ax.text(xc + cw + (0.15 if PRE22 else 0.22), yy + hh / 2, blurb(a, v), ha="left", va="center", fontsize=TS, linespacing=1.15)
if not PRE22:   # B's title on one line, moved left until it ends within the column's right edge (on B's swatches if that suffices)
    BT = "Transfer rates r(a→b), per in-panel call"; WBT = tw(BT, fontsize=FT, fontweight="bold"); REDGE = xc + cw + 0.22 + max(tw(blurb(a, 100 * R[a, tb]), fontsize=TS, linespacing=1.15) for a in range(4))
    XBT = min(XB - 0.32, REDGE - WBT); ax.text(XBT, T + TT, BT, ha="left", va="top", fontsize=FT, fontweight="bold")
    print(f"B's title from {XBT:.2f} to {XBT + WBT:.2f} in (B's swatches from {XB - 0.32:.2f}, the column's text ends {REDGE:.2f})")
# C: the rates into bc05 above every cutoff, and bc05's own share
CX4, CWD, CB, CHT = (4.6, 2.2, 1.0, 2.6) if PRE22 else (4.6 + SHIFT / 4, 2.2 + SHIFT / 4, 1.0, 2.4)
print(f"column moved right {SHIFT:.2f} in; C plots {CWD:.2f} x {CHT:.2f} in")
ax3 = fig.add_axes([1.15 / FW, CB / FH, CWD / FW, CHT / FH]); ax4 = fig.add_axes([CX4 / FW, CB / FH, CWD / FW, CHT / FH]); x = np.arange(D.G) / 1000
for a in (0, 1, 3): ax3.plot(x, 100 * Rc[a, tb, :], color=col[a], lw=1.8, label=rsym(a, tb)); ax3.scatter([0], [100 * R[a, tb]], color=col[a], s=28, zorder=4)
ax3.set_ylim(0, 2.3); ax3.set_xlim(0, 1); ax3.set_xticks([0, 0.5, 1]); ax3.set_xticklabels(["0", "0.5", "1"]); ax3.set_ylabel("IVT reads of a called bc05\nwith confidence ≥ c, as a share\nof a's in-panel calls (%)"); ax3.set_xlabel("confidence cutoff c"); ax3.legend(loc="upper right")
ax3.set_title("C   Misassignment rates\n      into bc05 above every\n      confidence cutoff" if PRE22 else "Misassignment rates\ninto bc05 above every\nconfidence cutoff", loc="left", fontsize=FT, fontweight="bold")
ax4.plot(x, 100 * Rc[tb, tb, :], color=col[tb], lw=2.2); ax4.scatter([0], [100 * R[tb, tb]], color=col[tb], s=28, edgecolor="0.3", zorder=4); ax4.set_ylim(0, 100); ax4.set_xlim(0, 1); ax4.set_xticks([0, 0.5, 1]); ax4.set_xticklabels(["0", "0.5", "1"])
ax4.set_ylabel("bc05 IVT reads called bc05\nwith confidence ≥ c, as a\nshare of its in-panel calls (%)"); ax4.set_xlabel("confidence cutoff c")
ax4.set_title(f"Own-barcode share\nof bc05, {rsym(tb, tb)},\nabove each cutoff", loc="left", fontsize=FT, fontweight="bold"); ax4.text(0.06, 88, f"{100 * R[tb, tb]:.1f}% at\nno cutoff", fontsize=TS, color="0.3", va="top")
if not PRE22:   # the letters apart from the titles, at each panel's left (A and C at the same x), level with the titles' tops
    fig.canvas.draw(); r_ = fig.canvas.get_renderer(); xl = min(YLAB.get_window_extent(renderer=r_).x0, ax3.get_tightbbox(r_).x0) / fig.dpi; LK = dict(ha="left", va="top", fontsize=LS, fontweight="bold")
    ax.text(xl, T + TT, "A", **LK); ax.text(XBT - 0.32, T + TT, "B", **LK); ax.text(xl, ax.transData.inverted().transform((0, ax3._left_title.get_window_extent(renderer=r_).y1))[1], "C", **LK)
out = os.path.join(mm.OUT, "FigS05_transfer_rates" + ("_pre22nov" if PRE22 else "") + ".png"); fig.savefig(out, dpi=300, bbox_inches="tight"); fig.savefig(out[:-4] + ".pdf", bbox_inches="tight"); print("wrote", os.path.basename(out))
