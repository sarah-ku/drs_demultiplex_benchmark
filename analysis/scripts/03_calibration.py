"""Spike-in calibration: every rule x spike-in source x target x model, scored per sample on species reads.
The module's prediction carries the evidence prior and select() returns a cutoff for every barcode with enough
calls (beyond a barcode's reach, the cutoff with the highest prediction); the column 'reached' now records whether the predicted
precision at the chosen cutoff reaches the target, not whether a cutoff was returned.
Outputs: tables/T60_calibration_per_sample.tsv, T61_calibration_summary.tsv, T62_reproduction_of_draft28.txt"""
import os, sys, itertools
import numpy as np, pandas as pd
import mm_common as mm, mm_calib as mc

cubes = mm.load_cubes()
TARGETS = [99.0, 99.5, 99.9]
rows = []
for model in mm.MODELS:
    D = mc.Data(cubes, model)
    for fc in D.runs:
        for rule, source in itertools.product(mc.RULES, mc.SOURCES):
            if rule == "read-off" and source == "averaged":
                continue
            P, Gd = mc.predict(D, fc, rule, source)
            for T in TARGETS:
                q = mc.select(P, Gd, T); ev = mc.evaluate(D, fc, q); met = mc.meets(P, q, T)
                for b in range(4):
                    sp = mm.SPECIES_AT[fc][b]
                    rows.append(dict(model=model, fc=fc, rule=rule, source=source, target=T, barcode=mm.PANEL_LABELS[mm.TOOL_OF_FC[fc]][b],
                                     panel_index=b, sample=sp, cutoff=mc.grid_to_score(model, q[b]), reached=met[b],
                                     predicted=(P[b][q[b]] if q[b] is not None else np.nan), achieved=ev["precision"][b],
                                     deviation=ev["precision"][b] - T, calls=ev["calls"][b], retention_of_sample=ev["retention"][b],
                                     run_precision=ev["run_precision"], run_retention=ev["run_retention"]))
per = pd.DataFrame(rows); mm.write_table(per, "T60_calibration_per_sample")

def summarise(g):
    d = g.deviation.to_numpy()
    runs = g.drop_duplicates(["fc"])
    return pd.Series(dict(n_samples=len(g), mean_abs_dev=np.mean(np.abs(d)), worst_dev=d.min(), best_dev=d.max(),
                          short_gt_0p25=int((d < -0.25).sum()), short_gt_0p10=int((d < -0.10).sum()), not_reached=int((~g.reached).sum()),
                          mean_sample_retention=g.retention_of_sample.mean(),
                          run_precision_min=runs.run_precision.min(), run_precision_max=runs.run_precision.max(),
                          run_retention_min=runs.run_retention.min(), run_retention_max=runs.run_retention.max()))
summ = per.groupby(["model", "target", "rule", "source"], sort=False).apply(summarise, include_groups=False).reset_index()
mm.write_table(summ, "T61_calibration_summary")

pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400)
print("\n=== WarpDemuX, mean over WDX4 and WDX10, targets 99 and 99.5 (compare with earlier working notes) ===")
w = per[per.model.isin(["WDX4", "WDX10"]) & per.target.isin([99.0, 99.5])]
t = w.groupby(["rule", "source"], sort=False).apply(lambda g: pd.Series(dict(
        mean_abs_dev=g.groupby(["model", "target"]).deviation.apply(lambda x: np.mean(np.abs(x))).mean(),
        short=int((g.deviation < -0.25).sum()), n=len(g), retention=g.retention_of_sample.mean())), include_groups=False)
print(t.round(3).to_string())
print("\n=== by model and target, own-run spike-ins ===")
print(summ[summ.source == "own run"][["model", "target", "rule", "mean_abs_dev", "worst_dev", "short_gt_0p25", "not_reached", "mean_sample_retention", "run_precision_min", "run_precision_max"]].round(3).to_string(index=False))

# ------------------------------------------------------------------ comparison with an earlier analysis
out = open(os.path.join(mm.TAB, "T62_reproduction_of_draft28.txt"), "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
say("\n=== Reproduction of the draft of the 28th (spike-in read-off, cis and trans, run-level species precision) ===")
say("draft: WDX4 99.12 to 99.23; WDX10 98.61 to 99.30 (99% target, cis); SeqTagger species precision 99.80 to 99.83")
for model in mm.MODELS:
    for restricted in ([False, True] if model != "SeqTagger" else [False]):
        D = mc.Data(cubes, model)
        if restricted:                      # keep only calls retained by the default workflow
            thr = {b: (mm.WDX4_CUTS[k][mm.WDX4_TIERS.index(99.0)] if model == "WDX4" else mm.WDX10_CUTS[k]) for b, k in enumerate(mm.WDX_BC)}
            for fc in D.runs:
                for b in range(4):
                    lo = int(round(thr[b] * 1000)); D.I[fc][:, b, :lo] = 0; D.S[fc][:, b, :lo] = 0
        for T in TARGETS:
            for source in ("own run", "other run"):
                res = []
                for fc in D.runs:
                    P, Gd = mc.predict(D, fc, "read-off", source)
                    if model == "SeqTagger":        # one common cutoff: pooled over the four barcodes
                        C, _ = D.ivt(mc.source_runs(model, fc, source)); tot = mm.suf(C.sum((0, 1))); cor = mm.suf(sum(C[b, b] for b in range(4)))
                        ok = (tot >= 100) & (100 * cor / np.maximum(tot, 1) >= T); q1 = int(np.argmax(ok)) if ok.any() else None; q = [q1] * 4
                    else:
                        q = mc.select(P, Gd, T)
                    ev = mc.evaluate(D, fc, q)
                    res.append((fc, ev["run_precision"], ev["run_retention"], [mc.grid_to_score(model, x) for x in q]))
                say(f"  {model:<10}{'default-retained calls only' if restricted else 'all raw predictions':<30} target {T}  {source:<10}" +
                    "   ".join(f"{fc}: precision {p:.3f} retention {r:.2f} cutoffs {c}" for fc, p, r, c in res))
out.close()
