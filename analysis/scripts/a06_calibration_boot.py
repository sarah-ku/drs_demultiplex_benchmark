"""Uncertainty and depth analyses for the calibration figure.
(1) Bootstrap of spike-in reads (B = 300): per-sample achieved precision for each rule, own-run spike-ins.
(2) Sets of IVT reads of a given size drawn WITH replacement from the IVT reads of a run (200 draws per size).
A cutoff is returned for every sample and every returned cutoff is scored. 'within_reach_pct' records the share of draws in which the predicted
precision at the chosen cutoff reaches the target for all four samples (mm_calib.meets), and
'target_not_reached_pct' its complement; 'cutoff_returned_pct' keeps its old meaning (a cutoff for every sample, now always so).
Outputs: tables/T66_calibration_bootstrap.tsv, T67_spikein_depth.tsv"""
import time, itertools
import numpy as np, pandas as pd
import mm_common as mm, mm_calib as mc
t0 = time.time(); cubes = mm.load_cubes(); rng = np.random.default_rng(20260929)
B = 300; TARGETS = [99.0, 99.5, 99.9]; RULES = ["read-off", "density-weighted", "abundance-corrected"]
rows = []
for model in ("WDX4", "WDX10"):
    D0 = mc.Data(cubes, model); store = {}
    for i in range(B):
        D = mc.Data(cubes, model, ivt=mc.resample_ivt(D0, rng))
        for fc in D.runs:
            for rule in RULES:
                for source in ("own run", "other run", "pooled"):
                    P, Gd = mc.predict(D, fc, rule, source)
                    for T in TARGETS:
                        q = mc.select(P, Gd, T); ev = mc.evaluate(D, fc, q)
                        store.setdefault((fc, rule, source, T), []).append(ev["precision"] + ev["retention"] + [ev["run_precision"], ev["run_retention"]])
    for (fc, rule, source, T), v in store.items():
        v = np.array(v)
        for b in range(4):
            rows.append(dict(model=model, fc=fc, rule=rule, source=source, target=T, panel_index=b, sample=mm.SPECIES_AT[fc][b],
                             mean=v[:, b].mean(), lo=np.percentile(v[:, b], 2.5), hi=np.percentile(v[:, b], 97.5), sd=v[:, b].std(),
                             short_gt_0p25_pct=100 * np.mean(v[:, b] < T - 0.25), retention_mean=v[:, 4 + b].mean(),
                             run_precision_mean=v[:, 8].mean(), run_precision_lo=np.percentile(v[:, 8], 2.5), run_precision_hi=np.percentile(v[:, 8], 97.5),
                             run_retention_mean=v[:, 9].mean(), run_retention_lo=np.percentile(v[:, 9], 2.5), run_retention_hi=np.percentile(v[:, 9], 97.5)))
    print(model, "bootstrap done", f"{time.time()-t0:.0f}s")
bt = pd.DataFrame(rows); mm.write_table(bt, "T66_calibration_bootstrap")

SIZES = [1000, 2000, 5000, 10000, 20000, 40000, 80000]; K = 200; rows = []
for model in ("WDX4", "WDX10"):
    D0 = mc.Data(cubes, model)
    for fc in D0.runs:
        full = cubes["H"][(model, fc, "IVT")]                      # [true, called 0..4, bin] incl. off-panel
        n_true = cubes["N"][(fc, "IVT")]
        cats = []
        for a in range(4):
            flat = full[a].ravel(); cats.append(np.append(flat, n_true[a] - flat.sum()))
        pool = np.concatenate(cats).astype(np.int64); L = len(cats[0])
        for size in SIZES:
            res = {(r, T): [] for r in ("read-off", "abundance-corrected", "conservative") for T in (99.0, 99.5)}
            for _ in range(K):
                draw = rng.multinomial(size, pool / pool.sum())
                ivt = np.zeros((4, 4, D0.G)); nI = np.zeros(4)
                for a in range(4):
                    seg = draw[a * L:(a + 1) * L]; nI[a] = seg.sum(); ivt[a] = seg[:-1].reshape(full[a].shape)[:4]
                D = mc.Data(cubes, model, ivt={fc: ivt, mc.other(model, fc): D0.I[mc.other(model, fc)]}); D.nI = {fc: nI, mc.other(model, fc): D0.nI[mc.other(model, fc)]}
                for rule in ("read-off", "abundance-corrected", "conservative"):
                    P, Gd = mc.predict(D, fc, "abundance-corrected" if rule == "conservative" else rule, "own run", offtarget="plus1" if rule == "conservative" else "observed")
                    for T in (99.0, 99.5):
                        q = mc.select(P, Gd, T); ev = mc.evaluate(D, fc, q); met = mc.meets(P, q, T)
                        dv = [p_ - T if x is not None else np.nan for p_, x in zip(ev["precision"], q)]          # every returned cutoff is scored (None only without MIN_CALLS calls)
                        res[(rule, T)].append(dv + [ev["run_precision"], ev["run_retention"], sum(not m for m in met)])
            for (rule, T), v in res.items():
                v = np.array(v); dev = v[:, :4]
                rows.append(dict(model=model, fc=fc, size=size, rule=rule, target=T, mean_abs_dev=np.nanmean(np.abs(dev)), median_abs_dev=np.nanmedian(np.abs(dev)),
                                 short_gt_0p25_pct=100 * np.nansum(dev < -0.25) / np.sum(~np.isnan(dev)), over_gt_0p25_pct=100 * np.nansum(dev > 0.25) / np.sum(~np.isnan(dev)),
                                 cutoff_returned_pct=100 * np.mean(~np.isnan(dev)), worst_sample_p5=np.nanpercentile(np.nanmin(dev, axis=1), 5),
                                 run_precision_median=np.median(v[:, 4]), run_precision_lo=np.percentile(v[:, 4], 2.5), run_precision_hi=np.percentile(v[:, 4], 97.5),
                                 run_retention_median=np.median(v[:, 5]), run_retention_lo=np.percentile(v[:, 5], 2.5), run_retention_hi=np.percentile(v[:, 5], 97.5),
                                 within_reach_pct=100 * np.mean(v[:, 6] == 0), target_not_reached_pct=100 * np.mean(v[:, 6] > 0)))
        print(model, fc, "depth done", f"{time.time()-t0:.0f}s")
dp = pd.DataFrame(rows); mm.write_table(dp, "T67_spikein_depth")
pd.set_option("display.width", 250)
print(bt[(bt.source == "own run") & (bt.target == 99.0)].pivot_table(index=["model", "fc", "sample"], columns="rule", values=["mean", "lo", "hi"]).round(2).to_string())
print(dp[dp.target == 99.0].pivot_table(index=["rule", "size"], columns="fc", values=["mean_abs_dev", "short_gt_0p25_pct", "cutoff_returned_pct"]).round(2).to_string())
