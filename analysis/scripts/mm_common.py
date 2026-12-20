"""Shared definitions for the merged-manuscript analysis. Everything reads from the per-read cache
built by 01_build_cache.py; nothing here writes outside this folder."""
import os
import json
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROJECT = os.path.dirname(ROOT)
CACHE = os.path.join(ROOT, "cache")
# ---- reference set and output root. Defaults: MAPQ >= 60 and at least 80% aligned, outputs in this folder.
# MM_REF selects the reference set used as "ref" by every script; MM_OUT redirects figures, tables and the draft.
REF_SET = os.environ.get("MM_REF", "aln80")
REF_COLS = {"aln80": "ref", "mapq60": "ref_mapq60", "aln90": "ref_aln90", "aln95": "ref_aln95", "nofilter": "ref_nofilter", "adapter": "ref_adapter", "seg3": "ref_seg3", "unsplit": "ref_unsplit"}   # unsplit (exploratory): MAPQ >= 60 and a single aligned segment
REF_LABEL = {"aln80": "MAPQ ≥ 60 and at least 80% of the read aligned", "mapq60": "MAPQ ≥ 60 (uniquely mapped)", "aln90": "MAPQ ≥ 60 and at least 90% aligned",
             "aln95": "MAPQ ≥ 60 and at least 95% aligned", "nofilter": "any primary alignment", "adapter": "adapter-proximal: the aligned segment nearest the 3′ end, MAPQ 60, with the remainder rule",
             "seg3": "3′-segment confident mapping: the aligned segment nearest the 3′ end, uniquely placed (MAPQ 60)",
             "unsplit": "MAPQ ≥ 60 and a single aligned segment (no supplementary alignment)"}
if REF_SET not in REF_COLS: raise SystemExit(f"MM_REF must be one of {sorted(REF_COLS)}, not {REF_SET!r}")
REF_COL = REF_COLS[REF_SET]
OUT = os.environ.get("MM_OUT", ROOT)
FIG = os.path.join(OUT, "figures")
TAB = os.path.join(OUT, "tables")
DRAFT = os.path.join(OUT, "draft")
CUBES = os.path.join(CACHE, "cubes.pkl" if REF_SET == "aln80" else f"cubes_{REF_SET}.pkl")
# ---- figure layout. "A" is an earlier layout; "B" is the layout of the paper, which run_all.sh sets.
LAYOUT = os.environ.get("MM_LAYOUT", "A" if REF_SET == "aln80" else "B")
if LAYOUT not in ("A", "B"): raise SystemExit(f"MM_LAYOUT must be A or B, not {LAYOUT!r}")
K_FLOOR = 20 if LAYOUT == "A" else 10      # misassigned IVT reads behind every barcode for a calibrated point to count as evidenced (10 under layout B)
DATA = os.environ.get("MM_DATA", os.path.join(PROJECT, "data"))     # the folder holding the files of the Zenodo record
MASTER = os.path.join(DATA, "master_table.tsv.gz")
SIDE = os.path.join(DATA, "warpdemux_predictions_condensed.tsv.gz")
SEQT_RAW = {fc: os.path.join(DATA, f"seqtagger_output_{fc}.tsv.gz") for fc in ("FC2", "FC3")}
SEGMENTS = os.path.join(DATA, "alignment_segments_FC*.tsv.gz")

# ---------------------------------------------------------------- design (verified against the data)
FCS = ["FC1", "FC2", "FC3", "FC4"]
TOOL_OF_FC = {"FC1": "WarpDemuX", "FC4": "WarpDemuX", "FC2": "SeqTagger", "FC3": "SeqTagger"}
RUNS = {"WDX4": ["FC1", "FC4"], "WDX10": ["FC1", "FC4"], "SeqTagger": ["FC2", "FC3"]}
MODELS = ["WDX4", "WDX10", "SeqTagger"]
SPECIES = ["ATH", "HSAP", "MMUS", "SCER"]
SPECIES_LONG = {"ATH": "A. thaliana", "HSAP": "H. sapiens", "MMUS": "M. musculus", "SCER": "S. cerevisiae"}
SPECIES_COMMON = {"ATH": "Arabidopsis", "HSAP": "human", "MMUS": "mouse", "SCER": "yeast"}
IVTS = ["AmpR", "mRFP1", "Firefly", "Renilla"]
IVT_OF_SPECIES = {"ATH": "AmpR", "HSAP": "mRFP1", "MMUS": "Firefly", "SCER": "Renilla"}     # fixed pairs
SPECIES_OF_IVT = {v: k for k, v in IVT_OF_SPECIES.items()}
WDX_BC = [3, 4, 5, 7]                       # loaded WarpDemuX barcodes (bc03, bc04, bc05, bc07)
WDX10_ALL = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12]
ST_BC = [1, 13, 25, 37]                     # loaded SeqTagger barcodes (b96 index); master labels BC-01..BC-04
PANEL_LABELS = {"WarpDemuX": ["bc03", "bc04", "bc05", "bc07"], "SeqTagger": ["SCBC-01", "SCBC-13", "SCBC-25", "SCBC-37"]}
# panel index (0..3) carried by each species on each flow cell
DESIGN = {"FC1": {"ATH": 0, "HSAP": 1, "MMUS": 2, "SCER": 3},
          "FC2": {"ATH": 0, "HSAP": 1, "MMUS": 2, "SCER": 3},
          "FC3": {"MMUS": 0, "SCER": 1, "ATH": 2, "HSAP": 3},
          "FC4": {"MMUS": 0, "SCER": 1, "ATH": 2, "HSAP": 3}}
SPECIES_AT = {fc: {i: s for s, i in d.items()} for fc, d in DESIGN.items()}   # fc -> panel index -> species

# SeqTagger default and WarpDemuX original ("shipped") per-barcode thresholds, panel order bc03,bc04,bc05,bc07
ST_DEFAULT_BASEQ = 50.0
WDX10_ORIG_99 = [0.86, 0.59, 0.40, 0.49]

# ---------------------------------------------------------------- palette (accepted 2026-09-15)
FC_COL = {"FC1": "#0072B2", "FC4": "#56B4E9", "FC2": "#1B7837", "FC3": "#74C476"}
TOOL_COL = {"WDX4": "#0072B2", "WDX10": "#56B4E9", "SeqTagger": "#1B7837"}
BC_COL = ["#D55E00", "#E6A100", "#CC79A7", "#882255"]          # panel index 0..3 (warm set)
SPECIES_COL_OCT25 = {"Arabidopsis": "#4F9D3B", "human": "#B98098", "mouse": "#ECCAD8", "yeast": "#B8860B"}   # species set (plant green, magenta, pink, ochre)
SPECIES_COL_NOV21 = {"Arabidopsis": "#90A800", "human": "#C16565", "mouse": "#8E75BF", "yeast": "#D88E45"}   # the colours of Figures 1 and 4 (olive, brick red, lavender, orange)
SPECIES_OLD = os.environ.get("MM_SPECIES_OLD", "0") == "1"   # 1 = the earlier colour set (scripts then write *_oldspecies)
SPECIES_COL = SPECIES_COL_OCT25 if SPECIES_OLD else SPECIES_COL_NOV21   # used in Fig 1B icons (v3 art), Fig 4B, S5-S7 (explainers), S9 (S19 published mock); S8 only with S8_KL=species; also the scripts/pD_* build figures
SPECIES_TEXT_NOV21 = {"Arabidopsis": "#768A00", "human": "#C16565", "mouse": "#8E75BF", "yeast": "#B17438"}   # text in species colours (explainers): olive and orange darkened (x0.825, x0.82) to the contrast of the red and lavender, ~3.9:1
REF_GREY = "0.35"
RUN_MARK = {0: "o", 1: "^"}                                     # run 1, run 2 of a tool
RUN_LS = {0: "-", 1: "--"}


def style():
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams.update({
        "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 9, "axes.titlesize": 10,
        "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
        "grid.alpha": 0.25, "grid.linewidth": 0.6, "figure.dpi": 100, "savefig.dpi": 300,
        "font.family": "DejaVu Sans", "legend.frameon": False})
    import matplotlib.pyplot as plt
    return plt


def save(fig, name):
    import matplotlib.pyplot as plt
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(FIG, name + ".pdf"), bbox_inches="tight")
    os.makedirs(os.path.join(FIG, "preview"), exist_ok=True)
    fig.savefig(os.path.join(FIG, "preview", name + ".png"), dpi=75, bbox_inches="tight")
    plt.close(fig)
    print("wrote", os.path.join("figures", name + ".png"))


def panel_letter(ax, letter, dx=-0.12, dy=1.06):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")


# ---------------------------------------------------------------- cache access
PRIMARY = {"exp_primary": "exp", "origin_primary": "origin", "scope_primary": "scope"}        # the primary-alignment label, by name, in every build
SWAP = {"exp": "exp_adapter", "origin": "origin_adapter", "scope": "scope_adapter"}            # under MM_REF=adapter the labels are the adapter-proximal ones (set 6)
SWAPS = {"adapter": SWAP, "seg3": {"exp": "exp_seg3", "origin": "origin_seg3", "scope": "scope_seg3"}}   # per set: the label columns that replace exp / origin / scope


def load(columns=None, ref_only=False, fcs=None):
    """Per-read cache. The column "ref" is the reference-set flag of the selected set (MM_REF); the flags of the
    other sets are available by name (ref_aln80, ref_mapq60, ref_aln90, ref_aln95, ref_nofilter, ref_adapter).
    Under MM_REF=adapter (set 6) or MM_REF=seg3 (set 7) the columns exp, origin and scope carry that set's labels; the
    primary-alignment labels are always available as exp_primary, origin_primary and scope_primary."""
    import pyarrow.parquet as pq
    req = None if columns is None else set(columns)
    if req is None: cols = None
    else:
        raw = set()
        for c in req - {"ref"}:
            if c in PRIMARY: raw.add(PRIMARY[c])
            elif REF_SET in SWAPS and c in SWAPS[REF_SET]: raw.add(SWAPS[REF_SET][c])
            else: raw.add(c)
        cols = sorted(raw | {"fc", REF_COL})
    df = pq.read_table(os.path.join(CACHE, "reads.parquet"), columns=cols).to_pandas()
    if REF_COL != "ref":
        if "ref" in df.columns: df = df.drop(columns=["ref"])
        df["ref"] = df[REF_COL].to_numpy()
    want = req if req is not None else set(df.columns) | set(PRIMARY)
    for c in want:
        if c in PRIMARY and PRIMARY[c] in df.columns: df[c] = df[PRIMARY[c]].to_numpy()     # aliases first, before any swap overwrites the raw column
    if REF_SET in SWAPS:
        for c in want:
            if c in SWAPS[REF_SET] and SWAPS[REF_SET][c] in df.columns: df[c] = df[SWAPS[REF_SET][c]].to_numpy()
    if ref_only:
        df = df[df.ref]
    if fcs is not None:
        df = df[df.fc.isin(fcs)]
    return df.reset_index(drop=True)


def write_table(df, name, index=False):
    os.makedirs(TAB, exist_ok=True)
    p = os.path.join(TAB, name + ".tsv")
    df.to_csv(p, sep="\t", index=index, float_format="%.6g")
    print("wrote", os.path.join("tables", name + ".tsv"))
    return p


# ---------------------------------------------------------------- numbers register
NUMBERS = os.path.join(TAB, "numbers.json")


def register(prefix, values, source):
    """Record numbers quoted in the manuscript. values: {key: value}. Keys are namespaced by prefix."""
    os.makedirs(TAB, exist_ok=True)
    d = json.load(open(NUMBERS)) if os.path.exists(NUMBERS) else {}
    for k, v in values.items():
        if isinstance(v, (np.floating, np.integer)):
            v = v.item()
        if isinstance(v, float) and (v != v or v in (float("inf"), float("-inf"))):
            v = None                                       # not a number: stored as missing, and the build stops if it is cited
        d[f"{prefix}.{k}"] = {"value": v, "source": source}
    json.dump(d, open(NUMBERS, "w"), indent=1, sort_keys=True)


def clear_prefix(prefix):
    """Remove every register key under a prefix, so that a script whose key set changed leaves no stale keys when rerun on its own."""
    if not os.path.exists(NUMBERS): return 0
    d = json.load(open(NUMBERS)); keys = [k for k in d if k.startswith(prefix + ".")]
    for k in keys: del d[k]
    json.dump(d, open(NUMBERS, "w"), indent=1, sort_keys=True); return len(keys)


def hu(v, nd=1):
    """Format with rounding half up, as the manuscript build does, so that figure labels and text agree (90.05 -> 90.1)."""
    from decimal import Decimal, ROUND_HALF_UP
    return f"{Decimal(repr(round(float(v), 9))).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP):.{nd}f}"


def pct(a, b):
    return 100.0 * a / b if b else float("nan")


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (100 * (c - h), 100 * (c + h))


# ---------------------------------------------------------------- original WarpDemuX thresholds
WDX4_TIERS = [95.0, 96.0, 97.0, 98.0, 99.0, 99.5, 99.9]
WDX4_CUTS = {3: [0.01, 0.01, 0.01, 0.01, 0.17, 0.40, 0.62],      # keyed by barcode number
             4: [0.02, 0.02, 0.02, 0.02, 0.28, 0.61, 0.99],
             5: [0.01, 0.01, 0.01, 0.03, 0.23, 0.52, 0.89],
             7: [0.03, 0.03, 0.03, 0.25, 0.47, 0.70, 0.99]}
WDX10_CUTS = {3: 0.86, 4: 0.59, 5: 0.40, 6: 0.47, 7: 0.49, 8: 0.77, 9: 0.57, 10: 0.75, 11: 0.78, 12: 0.49}
TAG = {"WDX4": "w4", "WDX10": "w10"}
G_WDX = 1000          # confidence grid: bin = round(conf * 1000), cutoff q keeps bins >= q
G_ST = 900            # baseQ grid at 0.1: bin = round(baseQ * 10)
OFF = 4               # code for an off-panel call in the 'called' axis of the count cubes


def suf(a):
    """Reverse cumulative sum along the last axis: counts at or above each grid point."""
    return np.cumsum(a[..., ::-1], axis=-1)[..., ::-1]


def load_cubes():
    import pickle
    return pickle.load(open(CUBES, "rb"))
