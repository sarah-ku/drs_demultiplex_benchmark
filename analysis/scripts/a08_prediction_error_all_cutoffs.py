"""How well does each rule predict achieved species precision at EVERY cutoff, not only at the selected ones?
Own-run IVT reads. Cutoffs with at least 1,000 species assignments and at least 100 IVT assignments to the barcode."""
import numpy as np, pandas as pd
import mm_common as mm, mm_calib as mc
cubes = mm.load_cubes(); rows = []
for model in ("WDX4", "WDX10"):
    D = mc.Data(cubes, model)
    for fc in D.runs:
        S = mm.suf(D.S[fc]); I = mm.suf(D.I[fc])
        for rule in ("read-off", "density-weighted", "abundance-corrected"):
            P, _ = mc.predict(D, fc, rule, "own run")
            for b in range(4):
                tot = S[:, b, :].sum(0); ach = 100 * S[b, b, :] / np.where(tot > 0, tot, np.nan); ok = (tot >= 1000) & (I[:, b, :].sum(0) >= 100) & ~np.isnan(P[b])
                e = P[b][ok] - ach[ok]
                rows.append(dict(model=model, fc=fc, rule=rule, panel_index=b, sample=mm.SPECIES_AT[fc][b], n_cutoffs=int(ok.sum()), mean_signed=e.mean(), mean_abs=np.abs(e).mean(), max_abs=np.abs(e).max(),
                                 mean_abs_above_98=np.abs(e[ach[ok] >= 98]).mean()))
t = pd.DataFrame(rows); mm.write_table(t, "TS7_prediction_error_all_cutoffs")
g = t.groupby("rule", sort=False)[["mean_signed", "mean_abs", "max_abs"]].agg({"mean_signed": "mean", "mean_abs": "mean", "max_abs": "max"}); print(g.round(3).to_string())
lo = t[t["sample"].isin(["HSAP", "MMUS"])].groupby("rule", sort=False).mean_signed.mean(); hi = t[t["sample"].isin(["ATH", "SCER"])].groupby("rule", sort=False).mean_signed.mean()
print("signed error, human and mouse:", lo.round(3).to_dict()); print("signed error, Arabidopsis and yeast:", hi.round(3).to_dict())
v = {}
for rule in g.index:
    k = rule.replace("-", "_"); v[f"allcut_{k}_mean_abs"] = float(g.loc[rule, "mean_abs"]); v[f"allcut_{k}_max_abs"] = float(g.loc[rule, "max_abs"]); v[f"allcut_{k}_signed_human_mouse"] = float(lo[rule]); v[f"allcut_{k}_signed_arabidopsis_yeast"] = float(hi[rule])
mm.register("calibcheck", v, "a08_prediction_error_all_cutoffs.py")
