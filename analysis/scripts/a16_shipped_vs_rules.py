"""Per-sample comparison of the original (shipped) thresholds with the calibration rules, on the species reference reads.
Original thresholds: WDX4 tiers for nominal 99%, 99.5% and 99.9%; the single WDX10 setting (nominal 99%). Rules: IVT read-off
and abundance-corrected, with IVT reads of the own run, the other run, or both pooled (from T60).
Outputs: tables/T85_shipped_vs_rules_per_case.tsv, tables/T85_shipped_vs_rules_summary.tsv; register prefix cmp."""
import numpy as np, pandas as pd
import mm_common as mm
C = mm.load_cubes(); H = C["H"]
tiers = {"WDX4": {T: [mm.WDX4_CUTS[b][mm.WDX4_TIERS.index(T)] for b in mm.WDX_BC] for T in (99.0, 99.5, 99.9)}, "WDX10": {99.0: [mm.WDX10_CUTS[b] for b in mm.WDX_BC]}}
des = pd.read_csv(mm.TAB + "/T11_design.tsv", sep="\t"); share = {(r.flow_cell, r.species): r.species_share for r in des.itertuples()}
rows = []
for model in ("WDX4", "WDX10"):
    for fc in mm.RUNS[model]:
        h = H[(model, fc, "species")]; nS = C["N"][(fc, "species")]
        for T, thr in tiers[model].items():
            q = [int(round(t * 1000)) for t in thr]
            for b in range(4):
                col = h[:, b, q[b]:].sum(axis=1); kept = sum(h[b, bb, q[bb]:].sum() for bb in range(4))
                rows.append(dict(model=model, fc=fc, target=T, sample=mm.SPECIES_AT[fc][b], share=share[(fc, mm.SPECIES_AT[fc][b])], setting="original thresholds", source="original",
                                 achieved=100 * col[b] / col.sum(), deviation=100 * col[b] / col.sum() - T, retention_of_sample=100 * kept / nS[b]))
per = pd.read_csv(mm.TAB + "/T60_calibration_per_sample.tsv", sep="\t")
x = per[per.model.isin(["WDX4", "WDX10"]) & per.rule.isin(["read-off", "abundance-corrected"]) & per.source.isin(["own run", "other run", "pooled"])].copy()
x["share"] = [share[(f, s)] for f, s in zip(x.fc, x["sample"])]
x = x.rename(columns={"rule": "setting"})[["model", "fc", "target", "sample", "share", "setting", "source", "achieved", "deviation", "retention_of_sample"]]
allr = pd.concat([pd.DataFrame(rows), x]).sort_values(["model", "target", "setting", "source", "fc", "share"]); mm.write_table(allr, "T85_shipped_vs_rules_per_case")
def summ(g): return pd.Series(dict(cases=len(g), mean_abs_dev=g.deviation.abs().mean(), worst=g.deviation.min(), best=g.deviation.max(), short_0p25=int((g.deviation < -0.25).sum()), retention=g.retention_of_sample.mean()))
s = allr.groupby(["model", "target", "setting", "source"]).apply(summ, include_groups=False).reset_index(); mm.write_table(s, "T85_shipped_vs_rules_summary")
v = {}
key = {"original thresholds": "original", "read-off": "read_off", "abundance-corrected": "abundance_corrected"}
for _, r in s.iterrows():
    k = f"{r.model}_{r.target:g}_{key[r.setting]}_{r.source.replace(' ', '_')}"
    for c in ("mean_abs_dev", "worst", "best", "retention"): v[f"{k}_{c}"] = float(r[c])
    v[f"{k}_short"] = int(r.short_0p25); v[f"{k}_cases"] = int(r.cases)
# WDX4 at 99 and 99.5 together (16 cases), original against the rule with own-run IVT reads
for setting, src in (("original thresholds", "original"), ("read-off", "own run"), ("abundance-corrected", "own run"), ("abundance-corrected", "other run"), ("abundance-corrected", "pooled")):
    g = allr[(allr.model == "WDX4") & allr.target.isin([99.0, 99.5]) & (allr.setting == setting) & (allr.source == src)]
    k = f"WDX4_99_99.5_{key[setting]}_{src.replace(' ', '_')}"; v[f"{k}_mean_abs_dev"] = float(g.deviation.abs().mean()); v[f"{k}_short"] = int((g.deviation < -0.25).sum()); v[f"{k}_cases"] = int(len(g)); v[f"{k}_worst"] = float(g.deviation.min()); v[f"{k}_retention"] = float(g.retention_of_sample.mean())
# both models, original where it exists (WDX4 99 and 99.5; WDX10 99) against the rule: 24 cases
o = allr[(allr.setting == "original thresholds") & (((allr.model == "WDX4") & allr.target.isin([99.0, 99.5])) | ((allr.model == "WDX10") & (allr.target == 99.0)))]
a = allr[(allr.setting == "abundance-corrected") & (allr.source == "own run") & (((allr.model == "WDX4") & allr.target.isin([99.0, 99.5])) | ((allr.model == "WDX10") & (allr.target == 99.0)))]
v["both_original_short"] = int((o.deviation < -0.25).sum()); v["both_original_cases"] = int(len(o)); v["both_original_worst"] = float(o.deviation.min())
v["both_abundance_corrected_short"] = int((a.deviation < -0.25).sum()); v["both_abundance_corrected_cases"] = int(len(a)); v["both_abundance_corrected_worst"] = float(a.deviation.min())
# retention per sample, original thresholds against the rule with own-run IVT reads
v["WDX4_99_99.5_retention_gap"] = v["WDX4_99_99.5_original_original_retention"] - v["WDX4_99_99.5_abundance_corrected_own_run_retention"]
v["WDX10_99_retention_gap"] = v["WDX10_99_abundance_corrected_own_run_retention"] - v["WDX10_99_original_original_retention"]
# the smallest and largest samples under the original WDX4 99% tier
g = allr[(allr.model == "WDX4") & (allr.target == 99.0) & (allr.setting == "original thresholds")]
v["WDX4_99_original_smallest_dev_min"] = float(g[g["sample"] == "MMUS"].deviation.min()); v["WDX4_99_original_smallest_dev_max"] = float(g[g["sample"] == "MMUS"].deviation.max())
v["WDX4_99_original_largest_dev_min"] = float(g[g["sample"] == "ATH"].deviation.min()); v["WDX4_99_original_largest_dev_max"] = float(g[g["sample"] == "ATH"].deviation.max())
mm.register("cmp", v, "a16_shipped_vs_rules.py")
pd.set_option("display.width", 250); print(s.round(2).to_string(index=False))
