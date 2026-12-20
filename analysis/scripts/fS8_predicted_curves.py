"""Supplementary Figure 8. Predicted against achieved precision curves per barcode: the curve a user can draw from the IVT reads
(dashed) over the curve the reference labels give (solid), for both WarpDemuX models in both runs."""
import numpy as np
import mm_common as mm, mm_calib as mc
plt = mm.style()
from matplotlib.lines import Line2D
cubes = mm.load_cubes()
fig, axes = plt.subplots(2, 2, figsize=(7.6, 6.4)); fig.subplots_adjust(left=0.1, right=0.98, top=0.93, bottom=0.1, hspace=0.42, wspace=0.3)
for r_, model in enumerate(("WDX4", "WDX10")):
    D = mc.Data(cubes, model)
    for c_, fc in enumerate(mm.RUNS[model]):
        ax = axes[r_, c_]; cv = mc.curves(D, fc, "abundance-corrected", "own run")
        for b in range(4):
            ok = cv[b]["ok"]; x = cv[b]["kept"][ok]
            ax.plot(x, cv[b]["achieved"][ok], color=mm.BC_COL[b], lw=1.3); ax.plot(x, cv[b]["predicted"][ok], color=mm.BC_COL[b], lw=1.1, ls="--")
        ax.set_xlim(0, 100); ax.set_ylim(96.5, 100.05); ax.set_title(f"{model}, {fc}", fontsize=9.5, loc="left")
        if c_ == 0: ax.set_ylabel("Precision of the barcode (%)")
        if r_ == 1: ax.set_xlabel("Assigned reads kept (%)")
        if r_ == 0 and c_ == 0:
            ax.legend(handles=[Line2D([], [], color="0.3", lw=1.3, label="achieved (species reads)"), Line2D([], [], color="0.3", lw=1.1, ls="--", label="predicted from IVT reads")] + [Line2D([], [], color=mm.BC_COL[i], lw=2, label=mm.PANEL_LABELS["WarpDemuX"][i]) for i in range(4)], fontsize=7, loc="lower left", ncol=2)
mm.save(fig, "FigS8_predicted_curves")
