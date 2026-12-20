"""The tools' own validation design, mirrored on the IVT reads. Each tool paper reports per-barcode precision and recall on a
balanced set of reads with one barcode each; here the four IVT spike-ins play that part, with the four origins given equal
weight, at the published thresholds (every WarpDemuX WDX4 tier, the WDX10 thresholds, SeqTagger with and without baseQ >= 50).
Beside each balanced value stands the same quantity in the library as sequenced (species reads, shares 13 to 43%), which is
what the abundance-corrected rule is about. Precision is in-panel precision throughout.
Outputs: tables/T88_balanced_mirror.tsv, tables/T88_balanced_mirror_run.tsv; register prefix mirror."""
import numpy as np, pandas as pd
import mm_common as mm
cubes = mm.load_cubes(); H, N = cubes["H"], cubes["N"]
def settings_for(model):
    if model == "WDX4": return [(f"{T:g}".replace(".", "p"), f"{T:g}% tier", T, [int(round(mm.WDX4_CUTS[b][i] * 1000)) for b in mm.WDX_BC]) for i, T in enumerate(mm.WDX4_TIERS)]
    if model == "WDX10": return [("99", "published (99% tier)", 99.0, [int(round(mm.WDX10_CUTS[b] * 1000)) for b in mm.WDX_BC])]
    return [("q0", "no cutoff", np.nan, [0] * 4), ("q50", "baseQ ≥ 50", np.nan, [int(round(mm.ST_DEFAULT_BASEQ * 10))] * 4)]
rows, runs = [], []
for model in mm.MODELS:
    tool = "SeqTagger" if model == "SeqTagger" else "WarpDemuX"; unit = 10.0 if model == "SeqTagger" else 1000.0
    for fc in mm.RUNS[model]:
        SI, SS = mm.suf(H[(model, fc, "IVT")]).astype(float), mm.suf(H[(model, fc, "species")]).astype(float); nI, nS = N[(fc, "IVT")].astype(float), N[(fc, "species")].astype(float)
        for key, label, target, qs in settings_for(model):
            I = np.array([[SI[a, b, qs[b]] for b in range(4)] for a in range(4)]); L = np.array([[SS[a, b, qs[b]] for b in range(4)] for a in range(4)])   # kept counts: origin a assigned to b at b's cutoff
            R = I / nI[:, None]                                                                                                                       # balanced: rates, every origin at equal weight
            for b in range(4):
                sp = mm.SPECIES_AT[fc][b]
                rows.append(dict(model=model, fc=fc, setting=key, setting_label=label, target=target, panel_index=b, barcode=mm.PANEL_LABELS[tool][b], species=sp, ivt=mm.IVT_OF_SPECIES[sp], cutoff=qs[b] / unit,
                                 ivt_reads=int(nI[b]), species_reads=int(nS[b]), sample_share_pct=100 * nS[b] / nS.sum(),
                                 balanced_precision=100 * R[b, b] / R[:, b].sum(), balanced_recall=100 * R[b, b], ivt_as_sequenced_precision=100 * I[b, b] / I[:, b].sum(),
                                 library_precision=100 * L[b, b] / L[:, b].sum(), library_recall=100 * L[b, b] / nS[b], library_minus_balanced=100 * (L[b, b] / L[:, b].sum() - R[b, b] / R[:, b].sum())))
            runs.append(dict(model=model, fc=fc, setting=key, setting_label=label, target=target, balanced_precision=100 * np.trace(R) / R.sum(), balanced_recall=100 * np.trace(R) / 4,
                             library_precision=100 * np.trace(L) / L.sum(), library_recall=100 * np.trace(L) / nS.sum()))
t = pd.DataFrame(rows); mm.write_table(t, "T88_balanced_mirror"); tr = pd.DataFrame(runs); mm.write_table(tr, "T88_balanced_mirror_run")
v = {}
HEAD = {"WDX4": ["99", "99p5", "99p9"], "WDX10": ["99"], "SeqTagger": ["q50", "q0"]}
for model in mm.MODELS:
    for key in HEAD[model]:
        g = t[(t.model == model) & (t.setting == key)]; k = f"{model}_{key}"
        for c_, nm in (("balanced_precision", "balanced"), ("library_precision", "library"), ("balanced_recall", "balanced_recall"), ("library_recall", "library_recall"), ("library_minus_balanced", "library_minus_balanced")):
            v[f"{k}_{nm}_min"] = float(g[c_].min()); v[f"{k}_{nm}_max"] = float(g[c_].max())
            for fc in mm.RUNS[model]: h = g[g.fc == fc]; v[f"{model}_{fc}_{key}_{nm}_min"] = float(h[c_].min()); v[f"{model}_{fc}_{key}_{nm}_max"] = float(h[c_].max())
        if model != "SeqTagger":
            for c_, nm in (("balanced_precision", "balanced"), ("library_precision", "library")):
                dev = g[c_] - g.target; v[f"{k}_{nm}_below_0p25"] = int((dev < -0.25).sum()); v[f"{k}_{nm}_mean_abs_dev"] = float(dev.abs().mean()); v[f"{k}_{nm}_worst_dev"] = float(dev.min()); v[f"{k}_n"] = int(len(g))
        for fc in mm.RUNS[model]:
            r_ = tr[(tr.model == model) & (tr.fc == fc) & (tr.setting == key)].iloc[0]; v[f"{model}_{fc}_{key}_balanced_run"] = float(r_.balanced_precision); v[f"{model}_{fc}_{key}_library_run"] = float(r_.library_precision)
for name, keys in (("99_99p5", ["99", "99p5"]), ("alltiers", [s[0] for s in settings_for("WDX4")])):
    g = t[(t.model == "WDX4") & t.setting.isin(keys)]
    for c_, nm in (("balanced_precision", "balanced"), ("library_precision", "library")):
        dev = g[c_] - g.target; v[f"WDX4_{name}_{nm}_below_0p25"] = int((dev < -0.25).sum()); v[f"WDX4_{name}_{nm}_mean_abs_dev"] = float(dev.abs().mean()); v[f"WDX4_{name}_{nm}_worst_dev"] = float(dev.min()); v[f"WDX4_{name}_n"] = int(len(g))
mm.register("mirror", v, "a19_balanced_mirror.py")
pd.set_option("display.width", 250)
print(t[t.setting.isin(["99", "99p5", "q50"])][["model", "fc", "setting", "barcode", "species", "sample_share_pct", "balanced_precision", "balanced_recall", "library_precision", "library_recall"]].round(2).to_string(index=False))
print(tr[tr.setting.isin(["99", "99p5", "q50"])].round(2).to_string(index=False))
