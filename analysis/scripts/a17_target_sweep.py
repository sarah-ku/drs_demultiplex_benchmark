"""Requested against achieved precision. IVT normalisation (the abundance-corrected rule, own-run IVT reads, cutoffs per barcode, with
the evidence prior of mm_calib) is swept over requested precisions from 97 to 99.95% in steps of 0.05, and each setting is scored on
the species ground-truth reads: precision, retention and recall per sample and for the run, the cutoffs, the predicted precision at
each cutoff and the highest precision each barcode can predict, the smallest number of misassigned IVT reads observed behind any
barcode at the chosen cutoffs (the evidence behind the prediction), and the same quantities over all barcodes, with WDX10's six unused
barcodes kept at their published thresholds. A cutoff is returned for every barcode at every request: beyond a
barcode's reach, the cutoff with the highest predicted precision (mm_calib.select). Rows with returned = True are those in which the
prediction reaches the request for every sample (mm_calib.meets); the other rows carry the best-available settings and feed only the
faint continuation of the calibrated curve. The run-level points are also compared with the single-cutoff curve, and the all-barcode accounting is checked against the
published-setting fractions (T01). Outputs: tables/T86_target_sweep.tsv; register prefix sweep."""
import numpy as np, pandas as pd
import mm_common as mm, mm_calib as mc
cubes = mm.load_cubes(); H = cubes["H"]
TARGETS = np.round(np.arange(97.0, 99.951, 0.05), 2)
rows, chk, v = [], [], {}
for model in ("WDX4", "WDX10"):
    dq = [int(round(mm.WDX4_CUTS[b][mm.WDX4_TIERS.index(99.0)] * 1000)) for b in mm.WDX_BC] if model == "WDX4" else [int(round(mm.WDX10_CUTS[b] * 1000)) for b in mm.WDX_BC]
    D = mc.Data(cubes, model)
    for fc in D.runs:
        SI, SS, nS = mm.suf(D.I[fc]), mm.suf(D.S[fc]), D.nS[fc]
        P, Gd = mc.predict(D, fc, "abundance-corrected", "own run")                                        # predicted precision per called barcode and cutoff; guard = species calls kept
        leaked = [SI[:, b, :].sum(0) - SI[b, b, :] for b in range(4)]                                     # misassigned IVT reads observed at or above each cutoff
        reach = [float(np.nanmax(np.where(Gd[b] >= mc.MIN_CALLS, P[b], np.nan))) for b in range(4)]       # the highest precision each barcode can predict
        off_kept = float(H[(model, fc, "species", "default")][:, 4].sum())                                 # off-panel assignments above their published thresholds (WDX10's unused barcodes; 0 for WDX4)
        # the single-cutoff curve of the run, for the comparison at equal retention
        tp = SS[np.arange(4), np.arange(4), :].sum(0); tot = SS.sum((0, 1)); ok = tot > 0
        r_env, p_env = 100 * tot[ok] / nS.sum(), 100 * tp[ok] / tot[ok]; o = np.argsort(r_env); r_env, p_env = r_env[o], p_env[o]
        # check of the all-barcode accounting: the loaded barcodes at their published cutoffs plus off_kept must give the published-setting fractions
        Kd = sum(SS[:, b, dq[b]].sum() for b in range(4)); TPd = sum(SS[b, b, dq[b]] for b in range(4))
        chk.append(dict(model=model, fc=fc, in_panel_pct=100 * Kd / nS.sum(), off_panel_pct=100 * off_kept / nS.sum(), in_panel_prec=100 * TPd / Kd))
        v[f"{model}_{fc}_reach_min"] = min(reach); v[f"{model}_{fc}_reach_max"] = max(reach)
        for T in TARGETS:
            q = mc.select(P, Gd, T); met = mc.meets(P, q, T); qs = [D.G - 1 if x is None else x for x in q]
            TP = sum(SS[b, b, qs[b]] for b in range(4)); K = sum(SS[:, b, qs[b]].sum() for b in range(4))
            r = dict(model=model, fc=fc, target=T, returned=all(met), run_precision=100 * TP / K, run_retention=100 * K / nS.sum(), run_recall=100 * TP / nS.sum(),
                     min_leaked=int(min(leaked[b][qs[b]] for b in range(4))), off_panel_kept=int(off_kept), all_assigned_pct=100 * (K + off_kept) / nS.sum(), all_precision=100 * TP / (K + off_kept))
            r["single_cutoff_precision_at_same_retention"] = float(np.interp(r["run_retention"], r_env, p_env))
            for b in range(4):
                kept_of_b = sum(SS[b, bb, qs[bb]] for bb in range(4)); den = SS[:, b, qs[b]].sum()
                r.update({f"sample_{b}": mm.SPECIES_AT[fc][b], f"cutoff_{b}": qs[b] / 1000, f"returned_{b}": met[b], f"predicted_{b}": float(P[b][qs[b]]), f"max_predicted_{b}": reach[b],
                          f"precision_{b}": (100 * SS[b, b, qs[b]] / den if den > 0 else np.nan), f"retention_{b}": 100 * kept_of_b / nS[b], f"recall_{b}": 100 * SS[b, b, qs[b]] / nS[b], f"leaked_{b}": int(leaked[b][qs[b]])})
            rows.append(r)
sw = pd.DataFrame(rows); mm.write_table(sw, "T86_target_sweep")
# the all-barcode check against the published-setting fractions
ck = pd.DataFrame(chk); t01 = pd.read_csv(mm.TAB + "/T01_default_fractions.tsv", sep="\t"); t01 = t01[t01.scope == "species"]
m = ck.merge(t01, on=["model", "fc"]); dmax = float(max((m.in_panel_pct - m.in_panel).abs().max(), (m.off_panel_pct - m.off_panel).abs().max(), (m.in_panel_prec - m.in_panel_precision).abs().max()))
v["allclass_check_max_abs_diff"] = dmax; v["reach_min_all"] = min(v[k] for k in v if k.endswith("_reach_min")); v["reach_max_all"] = max(v[k] for k in v if k.endswith("_reach_max"))
pd.set_option("display.width", 250); print(f"all-barcode accounting at the published cutoffs against T01: largest difference {dmax:.4f} points")
print(m[["model", "fc", "in_panel_pct", "in_panel", "off_panel_pct", "off_panel", "in_panel_prec", "in_panel_precision"]].round(3).to_string(index=False))
# register: statistics over the rows in which every sample's request lay within reach, in the evidenced regime at two floors (K20 = "thick"; K10 = "thick10")
ret = sw[sw.returned]; P4 = [f"precision_{b}" for b in range(4)]
for (model, fc), g in ret.groupby(["model", "fc"]):
    k = f"{model}_{fc}"; full = sw[(sw.model == model) & (sw.fc == fc)].sort_values("target"); last = full.iloc[-1]
    v[f"{k}_max_target_returned"] = float(g.target.max()); v[f"{k}_run_retention_at_end"] = float(last.run_retention); v[f"{k}_run_precision_at_end"] = float(last.run_precision)
    for T in (99.0, 99.5, 99.9):
        row = full[np.isclose(full.target, T)]
        if len(row): v[f"{k}_run_precision_at_{T:g}"] = float(row.run_precision.iloc[0]); v[f"{k}_run_retention_at_{T:g}"] = float(row.run_retention.iloc[0]); v[f"{k}_returned_at_{T:g}"] = bool(row.returned.iloc[0])
    for Kf, suf_, kk in ((20, "thick", "K20"), (10, "thick10", "K10")):
        thick = g[g.min_leaked >= Kf]
        v[f"{k}_ceiling_{kk}"] = float(thick.target.max()); v[f"{k}_run_retention_at_ceiling_{kk}"] = float(thick.run_retention.min())
        dev = np.abs(thick[P4].to_numpy() - thick.target.to_numpy()[:, None]); v[f"{k}_max_abs_sample_dev_{suf_}"] = float(dev.max()); v[f"{k}_mean_abs_sample_dev_{suf_}"] = float(dev.mean())
        hi = thick[thick.target >= 98.5]; v[f"{k}_max_abs_sample_dev_{suf_}_ge98p5"] = float(np.abs(hi[P4].to_numpy() - hi.target.to_numpy()[:, None]).max())
        v[f"{k}_max_abs_dev_from_single_cutoff_{suf_}"] = float(np.abs(thick.run_precision - thick.single_cutoff_precision_at_same_retention).max())
for kk in ("K20", "K10"):
    for fc in ("FC1", "FC4"):
        v[f"ceiling_{kk}_{fc}_min"] = min(v[f"WDX4_{fc}_ceiling_{kk}"], v[f"WDX10_{fc}_ceiling_{kk}"]); v[f"ceiling_{kk}_{fc}_max"] = max(v[f"WDX4_{fc}_ceiling_{kk}"], v[f"WDX10_{fc}_ceiling_{kk}"])
for Kf, suf_ in ((20, "thick"), (10, "thick10")):
    v[f"max_abs_sample_dev_{suf_}"] = max(v[k] for k in v if k.endswith(f"_max_abs_sample_dev_{suf_}")); v[f"max_abs_sample_dev_{suf_}_ge98p5"] = max(v[k] for k in v if k.endswith(f"_max_abs_sample_dev_{suf_}_ge98p5"))
    v[f"max_abs_dev_from_single_cutoff_{suf_}"] = max(v[k] for k in v if k.endswith(f"_max_abs_dev_from_single_cutoff_{suf_}"))
    # deviations per sample-request in the evidenced regime, below and from 99%
    long = []
    for _, r in ret[ret.min_leaked >= Kf].iterrows():
        for b in range(4): long.append((r.target, r[f"precision_{b}"] - r.target))
    L = pd.DataFrame(long, columns=["target", "dev"])
    for name, msk in (("ge99", L.target >= 99.0), ("lt99", L.target < 99.0)):
        g = L[msk]; v[f"max_shortfall_{suf_}_{name}"] = float(-g.dev.min()); v[f"short_cases_{suf_}_{name}"] = int((g.dev < -0.25).sum()); v[f"cases_{suf_}_{name}"] = int(len(g))
# deviations per sample-request over the rows in which the prediction reached the request for every sample (no evidence filter; the text cites these)
long = []
for _, r in ret.iterrows():
    for b in range(4): long.append((r.target, r[f"precision_{b}"] - r.target))
L = pd.DataFrame(long, columns=["target", "dev"])
for name, msk in (("ge99", L.target >= 99.0), ("lt99", L.target < 99.0)):
    g = L[msk]; v[f"max_shortfall_returned_{name}"] = float(-g.dev.min()); v[f"short_cases_returned_{name}"] = int((g.dev < -0.25).sum()); v[f"cases_returned_{name}"] = int(len(g))
for fc in ("FC1", "FC4"):                                                    # the highest request reached for every sample, range over the two models of a flow cell
    vals = [v[f"{m}_{fc}_max_target_returned"] for m in ("WDX4", "WDX10")]; v[f"max_target_returned_{fc}_min"] = min(vals); v[f"max_target_returned_{fc}_max"] = max(vals)
mm.register("sweep", v, "a17_target_sweep.py")
print(sw.groupby(["model", "fc"]).agg(targets=("target", "size"), returned=("returned", "sum"), max_target_returned=("target", lambda s: sw.loc[s.index][sw.loc[s.index].returned].target.max()),
                                      ceiling_K20=("min_leaked", lambda s: sw.loc[s.index][sw.loc[s.index].returned & (s >= 20)].target.max()), ceiling_K10=("min_leaked", lambda s: sw.loc[s.index][sw.loc[s.index].returned & (s >= 10)].target.max()),
                                      retention_at_end=("run_retention", "min"), precision_at_end=("run_precision", "last")).to_string())
print("highest precision each barcode can predict (own-run IVT reads):", {k: round(x, 3) for k, x in v.items() if k.endswith("reach_min") or k.endswith("reach_max")})
