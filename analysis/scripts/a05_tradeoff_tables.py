"""Precision-retention trade-off: tables behind Figure 5. One cutoff swept across all barcodes, per run, species reads."""
import numpy as np, pandas as pd
import mm_common as mm
cubes = mm.load_cubes(); H, N = cubes["H"], cubes["N"]
rows, pts = [], []
for model in mm.MODELS:
    G = mm.G_ST if model == "SeqTagger" else mm.G_WDX; sc = 10.0 if model == "SeqTagger" else 1000.0
    for ri, fc in enumerate(mm.RUNS[model]):
        for scope in ("species", "IVT"):
            c = mm.suf(H[(model, fc, scope)]).astype(float); n = N[(fc, scope)].sum()
            cor = sum(c[i, i] for i in range(4)); inp = c[:, :4].sum((0, 1)); off = c[:, 4].sum(0)
            for q in range(G + 1):
                if inp[q] < 100: continue
                lo, hi = mm.wilson(cor[q], inp[q])
                rows.append(dict(model=model, fc=fc, run=ri + 1, scope=scope, q=q, cutoff=q / sc, retention=100 * inp[q] / n, precision=100 * cor[q] / inp[q],
                                 precision_lo=lo, precision_hi=hi, recall=100 * cor[q] / n, in_panel_calls=inp[q], correct=cor[q], off_panel=off[q],
                                 assigned_all_classes=100 * (inp[q] + off[q]) / n, precision_all_classes=100 * cor[q] / (inp[q] + off[q])))
            # operating points with per-barcode original thresholds
            def point(label, thr):
                qq = [int(round(t * sc)) for t in thr]
                co = sum(c[i, i, qq[i]] for i in range(4)); ip = sum(c[:, i, qq[i]].sum() for i in range(4)); lo, hi = mm.wilson(co, ip)
                of = sum(c[:, 4, qq[i]].sum() for i in range(1)) if model != "WDX10" else c[:, 4, :].sum(0)[0] * 0
                if label in ("original 99%", "baseQ ≥ 50") and not (model == "WDX4" and label != "original 99%"):
                    t = H[(model, fc, scope, "default")]; co = float(np.trace(t[:, :4])); ip = float(t[:, :4].sum()); of = float(t[:, 4].sum()); lo, hi = mm.wilson(co, ip)   # the tool's own calls
                elif label == "no cutoff":
                    of = float(c[:, 4, 0].sum())
                else:
                    of = float("nan") if model == "WDX10" else 0.0
                pts.append(dict(model=model, fc=fc, run=ri + 1, scope=scope, setting=label, retention=100 * ip / n, precision=100 * co / ip, precision_lo=lo, precision_hi=hi,
                                recall=100 * co / n, in_panel_calls=ip, correct=co, off_panel=of, assigned_all_classes=100 * (ip + of) / n, precision_all_classes=100 * co / (ip + of)))
            if model == "WDX4":
                for k, tier in enumerate(mm.WDX4_TIERS): point(f"original {tier:g}%", [mm.WDX4_CUTS[b][k] for b in mm.WDX_BC])
            elif model == "WDX10":
                point("original 99%", [mm.WDX10_CUTS[b] for b in mm.WDX_BC])
            else:
                point("baseQ ≥ 50", [50.0] * 4)
            point("no cutoff", [0.0] * 4)
cur = pd.DataFrame(rows); pt = pd.DataFrame(pts)
mm.write_table(cur, "T50_tool_curves"); mm.write_table(pt, "T51_operating_points")

# precision at matched retention, and the curve's precision at each operating point's retention
def at_retention(g, r):
    g = g.sort_values("retention"); 
    if r > g.retention.max() or r < g.retention.min(): return np.nan, np.nan, np.nan
    i = (g.retention - r).abs().idxmin(); return g.loc[i, "precision"], g.loc[i, "precision_lo"], g.loc[i, "precision_hi"]
mr = []
for model in mm.MODELS:
    for fc in mm.RUNS[model]:
        g = cur[(cur.model == model) & (cur.fc == fc) & (cur.scope == "species")]
        for r in (30, 40, 50, 60, 70, 75, 80, 85, 87):
            p, lo, hi = at_retention(g, r); mr.append(dict(model=model, fc=fc, retention=r, precision=p, lo=lo, hi=hi))
mr = pd.DataFrame(mr); mm.write_table(mr, "T52_precision_at_matched_retention")
pt["curve_precision_at_same_retention"] = [at_retention(cur[(cur.model == x.model) & (cur.fc == x.fc) & (cur.scope == x.scope)], x.retention)[0] for _, x in pt.iterrows()]
pt["above_single_cutoff_curve"] = pt.precision - pt.curve_precision_at_same_retention
mm.write_table(pt, "T51_operating_points")
pd.set_option("display.width", 250)
print(pt[pt.scope == "species"][["model", "fc", "setting", "retention", "precision", "recall", "curve_precision_at_same_retention", "above_single_cutoff_curve"]].round(3).to_string(index=False))
print(mr.pivot_table(index="retention", columns=["model", "fc"], values="precision").round(3).to_string())
# from which retention upward are both SeqTagger runs above both runs of each WarpDemuX model?
grid = np.arange(5, 95, 0.5); v = {}
def interp(model, fc):
    g = cur[(cur.model == model) & (cur.fc == fc) & (cur.scope == "species")].sort_values("retention")
    return np.interp(grid, g.retention, g.precision, left=np.nan, right=np.nan)
st = np.vstack([interp("SeqTagger", f) for f in ("FC2", "FC3")])
for model in ("WDX4", "WDX10"):
    w = np.vstack([interp(model, f) for f in ("FC1", "FC4")])
    ok = np.nanmin(st, 0) > np.nanmax(w, 0); valid = ~np.isnan(st).any(0) & ~np.isnan(w).any(0)
    last_fail = grid[valid & ~ok].max() if (valid & ~ok).any() else None
    gap = st.mean(0) - w.mean(0)
    print(model, "both SeqTagger runs above both runs from retention >", last_fail, "| common range", grid[valid].min(), "to", grid[valid].max())
    v[f"{model}_st_above_from"] = None if last_fail is None else float(last_fail + 0.5); v[f"{model}_common_max"] = float(grid[valid].max())
    for r in (50, 60, 70, 80, 85):
        v[f"{model}_gap_at_{r}"] = float(gap[grid == r][0])
    mean_ok = (st.mean(0) >= w.mean(0)) | ~valid; v[f"{model}_mean_gap_min"] = float(np.nanmin(gap[valid])); 
for _, x in mr.iterrows(): v[f"{x.model}_{x.fc}_prec_at_{int(x.retention)}"] = None if pd.isna(x.precision) else float(x.precision)
for _, x in pt[pt.scope == "species"].iterrows():
    key = f"{x.model}_{x.fc}_" + x.setting.replace(" ", "_").replace("%", "").replace("≥", "ge")
    for c in ("retention", "precision", "recall", "above_single_cutoff_curve"): v[f"{key}_{c}"] = None if pd.isna(x[c]) else float(x[c])
for _, x in pt[pt.scope == "IVT"].iterrows():
    key = f"IVT_{x.model}_{x.fc}_" + x.setting.replace(" ", "_").replace("%", "").replace("≥", "ge")
    for c in ("retention", "precision", "recall"): v[f"{key}_{c}"] = float(x[c])
st_d = interp("SeqTagger", "FC2")
for model in mm.MODELS:
    for fc in mm.RUNS[model]:
        g = cur[(cur.model == model) & (cur.fc == fc) & (cur.scope == "species")]
        v[f"{model}_{fc}_precision_range_lo"] = float(g[g.retention >= 25].precision.min()); v[f"{model}_{fc}_precision_range_hi"] = float(g[g.retention >= 25].precision.max())
        v[f"{model}_{fc}_allclass_nocutoff"] = float(g.sort_values("q").precision_all_classes.iloc[0]); v[f"{model}_{fc}_allclass_best_ret25"] = float(g[g.assigned_all_classes >= 25].precision_all_classes.max())
        v[f"{model}_{fc}_max_recall"] = float(g.recall.max()); v[f"{model}_{fc}_max_retention"] = float(g.retention.max())
mm.register("tradeoff", v, "a05_tradeoff_tables.py")
for model in mm.MODELS:
    lo = [v[f"{model}_{fc}_precision_range_lo"] for fc in mm.RUNS[model]]; hi = [v[f"{model}_{fc}_precision_range_hi"] for fc in mm.RUNS[model]]
    v[f"{model}_precision_ret25_min"] = min(lo); v[f"{model}_precision_ret25_max"] = max(hi)
    a0 = [v[f"{model}_{fc}_allclass_nocutoff"] for fc in mm.RUNS[model]]; v[f"{model}_allclass_nocutoff_min"] = min(a0); v[f"{model}_allclass_nocutoff_max"] = max(a0)
for _, x in pt[pt.scope == "species"].iterrows():
    key = f"{x.model}_{x.fc}_" + x.setting.replace(" ", "_").replace("%", "").replace("≥", "ge")
    for c in ("assigned_all_classes", "precision_all_classes"): v[f"{key}_{c}"] = None if pd.isna(x[c]) else float(x[c])
# smallest margin by which both SeqTagger runs exceed both WarpDemuX runs, at low retention
for model in ("WDX4", "WDX10"):
    w = np.vstack([interp(model, f) for f in ("FC1", "FC4")]); m = np.nanmin(st, 0) - np.nanmax(w, 0)
    for r in (30, 60, 80, 85): v[f"{model}_margin_min_runs_at_{r}"] = float(m[grid == r][0])
mm.register("tradeoff", v, "a05_tradeoff_tables.py")
print({k: round(x, 3) for k, x in v.items() if ("ret25" in k or "allclass" in k or "margin" in k) and x is not None})
