"""The published thresholds and IVT normalisation at every WarpDemuX tier, per sample and run, under the ground truth selected by
MM_REF: the table behind Figure 4C and, for the two alternative ground truths, panel A of Supplementary Figure 11.
Output: tables/S11_tiers_<MM_REF>.tsv."""
import os, numpy as np, pandas as pd
import mm_common as mm
import mm_calib as mc
cubes = mm.load_cubes(); H, N = cubes["H"], cubes["N"]
rows = []
for model in ("WDX4", "WDX10"):
    tiers = [(T, [int(round(mm.WDX4_CUTS[b][i] * 1000)) for b in mm.WDX_BC]) for i, T in enumerate(mm.WDX4_TIERS)] if model == "WDX4" else [(99.0, [int(round(mm.WDX10_CUTS[b] * 1000)) for b in mm.WDX_BC])]
    D = mc.Data(cubes, model)
    for fc in mm.RUNS[model]:
        SS = mm.suf(H[(model, fc, "species")].astype(float))
        P, Gd = mc.predict(D, fc, "abundance-corrected", "own run")                      # the module's prediction (evidence prior) and its guard
        for T, oq in tiers:
            rq = mc.select(P, Gd, T); met = mc.meets(P, rq, T)
            if any(x is None for x in rq): continue
            for b in range(4):
                rows.append(dict(model=model, fc=fc, tier=T, barcode=f"bc{int(mm.WDX_BC[b]):02d}", species=mm.SPECIES_COMMON[mm.SPECIES_AT[fc][b]],
                                 cutoff_shipped=oq[b] / 1000, cutoff_ivt=rq[b] / 1000, precision_shipped=100 * SS[b, b, oq[b]] / SS[:, b, oq[b]].sum(), precision_ivt=100 * SS[b, b, rq[b]] / SS[:, b, rq[b]].sum(),
                                 predicted_ivt=float(P[b][rq[b]]), met_ivt=bool(met[b])))
td = pd.DataFrame(rows); td["dev_shipped"] = td.precision_shipped - td.tier; td["dev_ivt"] = td.precision_ivt - td.tier
out = os.path.join(mm.TAB, f"S11_tiers_{mm.REF_SET}.tsv"); td.to_csv(out, sep="\t", index=False, float_format="%.4f"); print("wrote", os.path.basename(out), len(td), "rows")
