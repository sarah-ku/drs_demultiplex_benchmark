"""How many IVT reads to spike in per sample. The abundance-corrected rule (and, for Figure 4E, the IVT read-off) is re-run on random
sub-samples of each run's IVT reads: the same number of reads drawn with replacement from each of the four IVT samples (K draws per size,
sizes from 250 to 8,000 reads per sample; the largest size stays within the smallest IVT sample of the data, so no draw is larger than the
reads it is drawn from; library as sequenced), and every draw is scored on the species reads: the mean distance of the four samples from
the requested precision, the worst sample, whether every sample received a cutoff ('returned'; Always, beyond a barcode's reach the
cutoff with the highest prediction) and whether the request lay within every sample's predicted reach ('within_reach': the predicted
precision at the chosen cutoff reaches the target, mm_calib.meets). Every returned cutoff is scored; the reach is reported beside the delivery (p_within_reach, min_size_reach95). Per size, three criteria for the abundance-corrected
rule: the share of draws in which the rule lands closer to the requested precision than the shipped thresholds (whose distance is fixed per
run and tier), the share within 0.25 points, and the share with no sample over 0.25 below target. The recommendation is the smallest size
at which a criterion holds in at least 95% of draws, per run and for all runs at once.
Outputs: tables/T90_spikein_recommendation.tsv (per size and rule), tables/T90_spikein_draws.tsv (per draw); register prefix spike
(cleared first, so that a rerun on its own leaves no stale keys)."""
import time, numpy as np, pandas as pd
import mm_common as mm, mm_calib as mc
t0 = time.time(); cubes = mm.load_cubes(); H, N = cubes["H"], cubes["N"]; rng = np.random.default_rng(11)
SIZES = [250, 500, 750, 1000, 1500, 2000, 2500, 3000, 4000, 5000, 6000, 8000]; K = 200; TARGETS = (99.0, 99.5); TOL = 0.25; CRIT = 0.95
RULES = ("abundance-corrected", "read-off"); MAIN = "abundance-corrected"
def shipped(model, fc, T):
    if model == "WDX10" and T != 99.0: return np.nan, [np.nan] * 4
    q = [int(round(mm.WDX4_CUTS[b][mm.WDX4_TIERS.index(T)] * 1000)) for b in mm.WDX_BC] if model == "WDX4" else [int(round(mm.WDX10_CUTS[b] * 1000)) for b in mm.WDX_BC]
    SS = mm.suf(H[(model, fc, "species")].astype(float)); devs = [100 * SS[b, b, q[b]] / SS[:, b, q[b]].sum() - T for b in range(4)]; return float(np.mean(np.abs(devs))), devs
draws, refs, pools = [], {}, {}
for model in ("WDX4", "WDX10"):
    D0 = mc.Data(cubes, model)
    for fc in D0.runs:
        full = H[(model, fc, "IVT")]; n_true = N[(fc, "IVT")]; cats = []
        for a in range(4): flat = full[a].ravel(); cats.append(np.append(flat, n_true[a] - flat.sum()).astype(np.int64))      # one histogram per IVT sample, uncalled reads included
        pools[fc] = [int(c.sum()) for c in cats]; assert max(SIZES) <= min(pools[fc]), (fc, pools[fc])                        # no draw larger than the sample it comes from
        for T in TARGETS: refs[(model, fc, T)] = shipped(model, fc, T)
        for size in SIZES:
            for k in range(K):
                ivt = np.zeros((4, 4, D0.G)); nI = np.zeros(4)
                for a in range(4): seg = rng.multinomial(size, cats[a] / cats[a].sum()); nI[a] = seg.sum(); ivt[a] = seg[:-1].reshape(full[a].shape)[:4]
                D = mc.Data(cubes, model, ivt={fc: ivt, mc.other(model, fc): D0.I[mc.other(model, fc)]}); D.nI = {fc: nI, mc.other(model, fc): D0.nI[mc.other(model, fc)]}
                for rule in RULES:
                    P, Gd = mc.predict(D, fc, rule, "own run")
                    for T in TARGETS:
                        q = mc.select(P, Gd, T); ev = mc.evaluate(D, fc, q); met = mc.meets(P, q, T); returned = all(x is not None for x in q)
                        dv = np.array([(p_ - T) if x is not None else np.nan for p_, x in zip(ev["precision"], q)])             # every returned cutoff is scored
                        fin = np.isfinite(dv)
                        draws.append(dict(model=model, fc=fc, rule=rule, size=size, draw=k, target=T, returned=returned, n_returned=int(fin.sum()), within_reach=all(met), n_within_reach=int(sum(met)),
                                          mean_abs_dev=(float(np.nanmean(np.abs(dv))) if fin.any() else np.nan), worst=(float(np.nanmin(dv)) if fin.any() else np.nan), run_retention=float(ev["run_retention"])))
        print(model, fc, f"{time.time()-t0:.0f}s", flush=True)
dr = pd.DataFrame(draws); mm.write_table(dr, "T90_spikein_draws"); rows = []
for (model, fc, rule, T, size), g in dr.groupby(["model", "fc", "rule", "target", "size"]):
    R = refs[(model, fc, T)][0]; ok = g.returned.to_numpy(); mad = g.mean_abs_dev.to_numpy(); worst = g.worst.to_numpy()
    rows.append(dict(model=model, fc=fc, rule=rule, target=T, size=size, shipped_mad=R, p_returned=100 * ok.mean(), p_within_reach=100 * g.within_reach.mean(), p_closer_than_shipped=(100 * np.mean(ok & (np.nan_to_num(mad, nan=9) < R)) if np.isfinite(R) else np.nan),
                     p_within_tol=100 * np.mean(ok & (np.nan_to_num(mad, nan=9) <= TOL)), p_no_sample_short=100 * np.mean(ok & (np.nan_to_num(worst, nan=-9) >= -TOL)),
                     mad_mean=(np.nanmean(mad) if np.isfinite(mad).any() else np.nan), mad_median=(np.nanmedian(mad) if np.isfinite(mad).any() else np.nan),
                     mad_p5=(np.nanpercentile(mad, 5) if np.isfinite(mad).any() else np.nan), mad_p95=(np.nanpercentile(mad, 95) if np.isfinite(mad).any() else np.nan), retention_median=g.run_retention.median()))
rec = pd.DataFrame(rows); mm.write_table(rec, "T90_spikein_recommendation")
# register: the abundance-corrected rule only; the prefix is cleared first
mm.clear_prefix("spike"); v = {"sizes_min": SIZES[0], "sizes_max": SIZES[-1], "draws_per_size": K}
for fc, p in pools.items(): v[f"pool_min_{fc}"] = min(p); v[f"pool_max_{fc}"] = max(p); v[f"pool_total_{fc}"] = sum(p)
rm = rec[rec.rule == MAIN]; dm = dr[dr.rule == MAIN]
def first_size(g, col):
    s = g.loc[g[col] >= 100 * CRIT, "size"]; return int(s.min()) if len(s) else None
for (model, fc, T), g in rm.groupby(["model", "fc", "target"]):
    k = f"{model}_{fc}_{T:g}"; v[f"{k}_shipped_mad"] = float(g.shipped_mad.iloc[0]) if np.isfinite(g.shipped_mad.iloc[0]) else None
    for col, nm in (("p_closer_than_shipped", "closer95"), ("p_within_tol", "within95"), ("p_no_sample_short", "noshort95"), ("p_within_reach", "reach95")): v[f"{k}_min_size_{nm}"] = first_size(g, col) if g[col].notna().any() else None
    for size in (500, 1000, 2000, 5000, 8000): r = g[g["size"] == size].iloc[0]; v[f"{k}_p_closer_{size}"] = float(r.p_closer_than_shipped) if np.isfinite(r.p_closer_than_shipped) else None; v[f"{k}_p_within_{size}"] = float(r.p_within_tol); v[f"{k}_mad_mean_{size}"] = float(r.mad_mean); v[f"{k}_p_reach_{size}"] = float(r.p_within_reach)
for T in TARGETS:
    for col, nm in (("p_closer_than_shipped", "closer95"), ("p_within_tol", "within95"), ("p_no_sample_short", "noshort95"), ("p_within_reach", "reach95")):
        g = rm[(rm.target == T) & rm[col].notna()]; ok_sizes = [s for s in SIZES if len(g[g["size"] == s]) and (g[g["size"] == s][col] >= 100 * CRIT).all()]
        v[f"{T:g}_min_size_{nm}_all_runs"] = int(min(ok_sizes)) if ok_sizes else None
    # pooled over the runs that have a shipped reference: share of draws closer than shipped, by size
    g = dm[dm.target == T].merge(rm[["model", "fc", "target", "size", "shipped_mad"]], on=["model", "fc", "target", "size"]); g = g[np.isfinite(g.shipped_mad)]
    for size in SIZES: h = g[g["size"] == size]; v[f"{T:g}_p_closer_pooled_{size}"] = float(100 * np.mean(h.returned & (h.mean_abs_dev.fillna(9) < h.shipped_mad))); v[f"{T:g}_p_within_pooled_{size}"] = float(100 * np.mean(h.returned & (h.mean_abs_dev.fillna(9) <= TOL)))
    h = dm[dm.target == T]
    for size in SIZES: v[f"{T:g}_p_reach_pooled_{size}"] = float(100 * h[h["size"] == size].within_reach.mean())
mm.register("spike", v, "a21_spikein_recommendation.py")
pd.set_option("display.width", 250); print("IVT reads per sample in the data:", pools)
print(rm.pivot_table(index=["target", "size"], columns=["model", "fc"], values="p_closer_than_shipped").round(1).to_string())
print(rm.pivot_table(index=["target", "size"], columns=["model", "fc"], values="p_within_tol").round(1).to_string()); print({k: x for k, x in v.items() if "min_size" in k}); print(f"done {time.time()-t0:.0f}s")
