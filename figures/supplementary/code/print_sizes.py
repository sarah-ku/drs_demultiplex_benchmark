"""Print-size rules for the figures: Arial throughout, nothing under 7 pt and plot titles at least 8 pt when a figure is printed at full page width (17.5 cm)."""
import math
import matplotlib as mpl
from matplotlib.text import Text

WIDTH_IN = 17.5 / 2.54
PAD_IN = 0.1                                                                     # savefig's pad_inches with bbox_inches="tight"


def use_arial():
    mpl.rcParams.update({"font.family": "Arial", "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                         "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial", "mathtext.cal": "Arial"})


def print_scale(fig):
    fig.canvas.draw(); bb = fig.get_tightbbox(fig.canvas.get_renderer())
    return WIDTH_IN / (bb.width + 2 * PAD_IN)


def _up(pt, scale):                                                              # the file size, in half points, that prints at >= pt
    return math.ceil(pt / scale * 2 - 1e-9) / 2


def enforce(fig, text_pt=7.2, label_pt=7.8, title_pt=8.4, titles=(), labels=(), max_rounds=6):
    raised = {"text": 0, "label": 0, "title": 0}
    for _ in range(max_rounds):
        sc = print_scale(fig); changed = False
        role = {}
        for ax in fig.axes:
            for t in (ax.title, ax._left_title, ax._right_title): role[id(t)] = "title"
            for t in (ax.xaxis.label, ax.yaxis.label): role[id(t)] = "label"
        for t in titles: role[id(t)] = "title"
        for t in labels: role[id(t)] = "label"
        floor = {"text": text_pt, "label": label_pt, "title": title_pt}
        for ax in fig.axes:                                                      # tick labels through tick_params, so new ticks keep the size
            for axis, which in ((ax.xaxis, "x"), (ax.yaxis, "y")):
                tl = [t for t in axis.get_ticklabels(which="both") if t.get_visible() and t.get_text()]
                if not tl: continue
                need = _up(text_pt, sc)
                if min(t.get_fontsize() for t in tl) < need - 1e-9:
                    ax.tick_params(axis=which, which="both", labelsize=max(need, max(t.get_fontsize() for t in tl))); raised["text"] += 1; changed = True
        ticklabels = {id(t) for ax in fig.axes for axis in (ax.xaxis, ax.yaxis) for t in axis.get_ticklabels(which="both")}
        for t in fig.findobj(Text):
            if id(t) in ticklabels or not t.get_visible() or not t.get_text().strip(): continue
            r = role.get(id(t), "text"); need = _up(floor[r], sc)
            if t.get_fontsize() < need - 1e-9: t.set_fontsize(need); raised[r] += 1; changed = True
        if not changed: break
    return print_scale(fig), raised
