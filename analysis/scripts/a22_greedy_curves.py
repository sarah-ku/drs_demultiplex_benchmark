"""Precision against retention under per-barcode allocation, every model and run. From no cutoff, one barcode's cutoff is raised by
one occupied confidence bin at a time, always the barcode whose next slice has the lowest local precision, and every step is scored on
the species ground-truth reads (in-panel precision; retention of all species reads of the run). Three orderings: GREEDY, the IVT
normalisation curve: the local precision of each slice estimated from the run's own IVT reads (sample sizes times per-bin IVT rates
with the evidence prior, made monotone within each barcode by isotonic regression; mm_calib.local_precision); ORACLE: the slice's
precision measured on the species truth, perfect knowledge of the next slice of every barcode (benchmark only; it still looks one
slice ahead, so where local precision is not monotone in confidence it can fall below the single cutoff, as it does for SeqTagger);
SINGLE: slices removed in order of confidence regardless of barcode, the single-cutoff sweep. SeqTagger is treated the same way on
its baseQ grid.
Each step also records the four cutoffs, the smallest number of misassigned IVT reads observed behind any barcode at those cutoffs
(the evidence behind the ordering) and the run precision the IVT reads predict for the kept reads (sizes times cumulative rates with the
prior), so that a figure can mark where the evidence runs out and compare prediction with achievement along the curve.
Outputs: tables/T55_greedy_curves.tsv (every step of every curve); register prefix greedy (cleared first): the starting point of each
run, precision at matched retention for each ordering, the gains over the single cutoff by retention band and the share of the oracle's
gain that the IVT estimate captures, and the highest retention at which each curve holds 99, 99.5 and 99.9% precision."""
import numpy as np, pandas as pd
import mm_common as mm, mm_calib as mc
cubes = mm.load_cubes()
POLICIES = ("greedy", "oracle", "single"); RET_GRID = np.round(np.arange(5.0, 99.001, 0.1), 1)
MARKS = (90, 85, 80, 70, 60, 50, 40, 30, 20); BANDS = ((10, 30), (30, 60), (60, 80), (80, 95)); LEVELS = (99.0, 99.5, 99.9)


greedy = mc.greedy_allocation          # the policy lives in the module (shared with the supplementary figures)


def at_retention(R, P, grid):
    """Precision along a curve at the retentions in grid (linear between steps; NaN outside the curve's range)."""
    o = np.argsort(R); return np.where((grid <= R.max()) & (grid >= R.min()), np.interp(grid, R[o], P[o]), np.nan)


rows, store = [], {}
for model in mm.MODELS:
    D = mc.Data(cubes, model)
    for fc in D.runs:
        S = D.S[fc]; n_sb = S.sum(0); c_sb = np.stack([S[b, b, :] for b in range(4)]); nS_tot = D.nS[fc].sum(); G = D.G
        with np.errstate(invalid="ignore", divide="ignore"): oracle_key = np.where(n_sb > 0, c_sb / n_sb, np.inf)
        L = mc.local_precision(D, fc); greedy_key = np.where(np.isfinite(L), L, np.inf) + 1e-9 * np.arange(G)[None, :]
        keys = {"greedy": greedy_key, "oracle": oracle_key, "single": np.tile(np.arange(G, dtype=float), (4, 1))}
        SI = mm.suf(D.I[fc]); leaked = np.stack([SI[:, b, :].sum(0) - SI[b, b, :] for b in range(4)])          # misassigned IVT reads observed at or above each cutoff, per called barcode
        Rc = D.rates(model, fc, "own run", cumulative=True); pi = D.abundance(fc, Rc[:, :, 0])                 # the prediction's ingredients (prior included)
        for pol, key in keys.items():
            R, P, Q = greedy(key, n_sb, c_sb, nS_tot); store[(model, fc, pol)] = (R, P)
            ml = leaked[np.arange(4)[None, :], Q].min(1)                                                           # weakest barcode's evidence at each step
            exp_ = pi[:, None, None] * Rc[:, :, :]                                                                 # expected calls [a, b, q]
            cor = sum(exp_[b, b, Q[:, b]] for b in range(4)); tot = sum(exp_[:, b, Q[:, b]].sum(0) for b in range(4))
            with np.errstate(invalid="ignore", divide="ignore"): pred = np.where(tot > 0, 100 * cor / tot, np.nan)
            rows += [dict(model=model, fc=fc, policy=pol, step=i, retention=r_, precision=p_, predicted_precision=pr_, min_leaked=int(m_), **{f"cutoff_{b}": mc.grid_to_score(model, int(Q[i, b])) for b in range(4)})
                     for i, (r_, p_, pr_, m_) in enumerate(zip(R, P, pred, ml))]
tab = pd.DataFrame(rows); mm.write_table(tab, "T55_greedy_curves")

mm.clear_prefix("greedy"); v = {"retention_grid_step": 0.1}
band_means = {}
for model in mm.MODELS:
    for fc in mm.RUNS[model]:
        k = f"{model}_{fc}"; R0, P0 = store[(model, fc, "greedy")]; v[f"{k}_start_retention"] = float(R0[0]); v[f"{k}_start_precision"] = float(P0[0])
        I = {pol: at_retention(*store[(model, fc, pol)], RET_GRID) for pol in POLICIES}
        for pol in POLICIES:
            R, P = store[(model, fc, pol)]
            for m_ in MARKS:
                x = at_retention(R, P, np.array([float(m_)]))[0]; v[f"{k}_{pol}_at_{m_}"] = None if np.isnan(x) else float(x)
            for lev in LEVELS:
                ok = P >= lev; v[f"{k}_{pol}_retention_at_{lev:g}"] = float(R[ok].max()) if ok.any() else None
        for lo, hi in BANDS:
            msk = (RET_GRID >= lo) & (RET_GRID <= hi) & np.isfinite(I["single"]) & np.isfinite(I["greedy"]) & np.isfinite(I["oracle"])
            if not msk.any(): continue
            og = I["oracle"][msk] - I["single"][msk]; gg = I["greedy"][msk] - I["single"][msk]; go = I["greedy"][msk] - I["oracle"][msk]
            v[f"{k}_oracle_minus_single_{lo}_{hi}_mean"] = float(og.mean()); v[f"{k}_oracle_minus_single_{lo}_{hi}_max"] = float(og.max())
            v[f"{k}_greedy_minus_single_{lo}_{hi}_mean"] = float(gg.mean()); v[f"{k}_greedy_minus_single_{lo}_{hi}_min"] = float(gg.min()); v[f"{k}_greedy_minus_single_{lo}_{hi}_max"] = float(gg.max())
            v[f"{k}_greedy_minus_oracle_{lo}_{hi}_mean"] = float(go.mean()); v[f"{k}_greedy_minus_oracle_{lo}_{hi}_min"] = float(go.min())
            v[f"{k}_greedy_share_of_oracle_gain_{lo}_{hi}"] = float(100 * gg.mean() / og.mean()) if og.mean() >= 0.01 else None      # meaningless where the oracle gains under a hundredth of a point
            band_means.setdefault((model, lo, hi), []).append((float(og.mean()), float(gg.mean()), float(np.abs(gg).max())))
        ok = np.isfinite(I["single"]) & np.isfinite(I["greedy"]); d = I["greedy"][ok] - I["single"][ok]
        v[f"{k}_greedy_minus_single_abs_max"] = float(np.abs(d).max()); v[f"{k}_greedy_minus_single_mean"] = float(d.mean())
for (model, lo, hi), vals in band_means.items():
    a = np.array(vals); v[f"{model}_oracle_minus_single_{lo}_{hi}_mean_over_runs"] = float(a[:, 0].mean()); v[f"{model}_greedy_minus_single_{lo}_{hi}_mean_over_runs"] = float(a[:, 1].mean()); v[f"{model}_greedy_minus_single_{lo}_{hi}_abs_max_over_runs"] = float(a[:, 2].max())
for ret in (60, 80, 85, 90):                                                 # the curves as drawn in Figure 5, mean of the two runs, and SeqTagger minus WarpDemuX at matched retention
    for model in mm.MODELS:
        pol = "single" if model == "SeqTagger" else "greedy"; vals = [v.get(f"{model}_{fc}_{pol}_at_{ret}") for fc in mm.RUNS[model]]
        if all(x is not None for x in vals): v[f"{model}_mean_at_{ret}"] = float(np.mean(vals))
    for model in ("WDX4", "WDX10"):
        if f"SeqTagger_mean_at_{ret}" in v and f"{model}_mean_at_{ret}" in v: v[f"gap_{model}_at_{ret}"] = v[f"SeqTagger_mean_at_{ret}"] - v[f"{model}_mean_at_{ret}"]
mm.register("greedy", v, "a22_greedy_curves.py")
pd.set_option("display.width", 250)
print("precision at matched retention (%):"); print(pd.DataFrame([dict(model=m, fc=fc, policy=p, **{str(x): v.get(f"{m}_{fc}_{p}_at_{x}") for x in MARKS}) for m in mm.MODELS for fc in mm.RUNS[m] for p in POLICIES]).round(3).to_string(index=False))
print("gain over the single cutoff by retention band (points; oracle, greedy, share captured):")
for m in mm.MODELS:
    for fc in mm.RUNS[m]:
        print(f"  {m} {fc}: " + "; ".join(f"{lo}-{hi}%: oracle {v.get(f'{m}_{fc}_oracle_minus_single_{lo}_{hi}_mean', float('nan')):+.3f}, greedy {v.get(f'{m}_{fc}_greedy_minus_single_{lo}_{hi}_mean', float('nan')):+.3f}"
                                      + (f" ({v[f'{m}_{fc}_greedy_share_of_oracle_gain_{lo}_{hi}']:.0f}%)" if v.get(f"{m}_{fc}_greedy_share_of_oracle_gain_{lo}_{hi}") is not None else "") for lo, hi in BANDS if f"{m}_{fc}_oracle_minus_single_{lo}_{hi}_mean" in v))
print("highest retention holding 99 / 99.5 / 99.9% precision, greedy:", {f"{m}_{fc}": tuple(v.get(f"{m}_{fc}_greedy_retention_at_{lev:g}") for lev in LEVELS) for m in mm.MODELS for fc in mm.RUNS[m]})
