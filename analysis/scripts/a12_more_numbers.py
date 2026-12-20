"""Further numbers for the revised text and Table 1. Also writes small tables for numbers that had no table of their own."""
import json, numpy as np, pandas as pd
import mm_common as mm
n = json.load(open(mm.NUMBERS)); g = lambda k: n[k]["value"]; v = {}
# IVT reads as a share of all reads, per flow cell
for fc in mm.FCS: v[f"ivt_share_of_all_reads_{fc}"] = 100 * g(f"design.ivt_ref_{fc}") / g(f"design.reads_{fc}")
# Table 1, one row per model and setting
per = pd.read_csv(mm.TAB + "/T60_calibration_per_sample.tsv", sep="\t"); rec = pd.read_csv(mm.TAB + "/T71_recovery_per_sample.tsv", sep="\t"); y = pd.read_csv(mm.TAB + "/T70_yield_all_reads.tsv", sep="\t")
rows = []
for model in mm.MODELS:
    a = y[(y.model == model) & (y.setting == "published")]; b = rec[(rec.model == model) & (rec.setting == "published")]
    rows.append(dict(model=model, setting="published", target="", run_precision_min=a.run_precision.min(), run_precision_max=a.run_precision.max(), sample_precision_min=b.precision.min(), sample_precision_max=b.precision.max(),
                     retention_min=a.run_retention.min(), retention_max=a.run_retention.max(), correct_min=(a.run_precision * a.run_retention / 100).min(), correct_max=(a.run_precision * a.run_retention / 100).max(), samples_below_target=""))
for model in ("WDX4", "WDX10"):
    for T in (99.0, 99.5, 99.9):
        w = per[(per.model == model) & (per.rule == "abundance-corrected") & (per.source == "own run") & (per.target == T)]; r_ = w.drop_duplicates("fc")
        rows.append(dict(model=model, setting="abundance-corrected", target=T, run_precision_min=r_.run_precision.min(), run_precision_max=r_.run_precision.max(), sample_precision_min=w.achieved.min(), sample_precision_max=w.achieved.max(),
                         retention_min=r_.run_retention.min(), retention_max=r_.run_retention.max(), correct_min=(r_.run_precision * r_.run_retention / 100).min(), correct_max=(r_.run_precision * r_.run_retention / 100).max(),
                         samples_below_target=f"{int((w.achieved < T).sum())} of {len(w)}", beyond_reach=int((~w.reached.astype(bool)).sum()), predicted_min=w.predicted.min(), predicted_max=w.predicted.max()))   # the request not reached by the prediction; the predicted precision over the eight sample-runs
t1 = pd.DataFrame(rows); mm.write_table(t1, "T99_table1")
for _, x in t1.iterrows():
    k = f"t1_{x.model}_{x.setting.replace('-', '_')}" + (f"_{x.target:g}" if x.target != "" else "")
    for c in ("run_precision_min", "run_precision_max", "sample_precision_min", "sample_precision_max", "retention_min", "retention_max", "correct_min", "correct_max"): v[f"{k}_{c}"] = float(x[c])
    v[f"{k}_below"] = x.samples_below_target
    if x.setting != "published": v[f"{k}_beyond_reach"] = int(x.beyond_reach); v[f"{k}_predicted_min"] = float(x.predicted_min); v[f"{k}_predicted_max"] = float(x.predicted_max)
# SeqTagger retention of the three other barcodes
pb = pd.read_csv(mm.TAB + "/T20_default_per_barcode.tsv", sep="\t"); s = pb[(pb.model == "SeqTagger") & (pb.scope == "species")]
v["st_other_barcodes_retention_min"] = float(s[s.panel_index != 3].retention.min()); v["st_other_barcodes_retention_max"] = float(s[s.panel_index != 3].retention.max())
v["st37_retention_min"] = float(s[s.panel_index == 3].retention.min()); v["st37_retention_max"] = float(s[s.panel_index == 3].retention.max())
w10 = pb[(pb.model == "WDX10") & (pb.scope == "species")]; v["wdx10_yeast_bc04_FC4_retention"] = float(w10[(w10.fc == "FC4") & (w10["sample"] == "SCER")].retention.iloc[0])
v["wdx10_mouse_precision_min"] = float(w10[w10["sample"] == "MMUS"].precision.min()); v["wdx10_mouse_precision_max"] = float(w10[w10["sample"] == "MMUS"].precision.max())
# thinning: shares per factor
t80 = pd.read_csv(mm.TAB + "/T80_composition_shift.tsv", sep="\t")
for f, x in t80[t80.rule == "published"].groupby("factor"):
    v[f"thin_f{f:g}_share_min"] = float(x.share_of_library.min()); v[f"thin_f{f:g}_share_max"] = float(x.share_of_library.max())
    for m in mm.MODELS:
        z = x[x.model == m].groupby(["fc", "rare_sample"]).achieved.mean(); v[f"thin_f{f:g}_{m}_precision_min"] = float(z.min()); v[f"thin_f{f:g}_{m}_precision_max"] = float(z.max()); v[f"thin_f{f:g}_{m}_precision_mean"] = float(z.mean())
# WarpDemuX libraries only: size ratio
des = pd.read_csv(mm.TAB + "/T11_design.tsv", sep="\t"); r = des[des.flow_cell.isin(["FC1", "FC4"])].groupby("flow_cell").species_reference_reads.agg(lambda z: z.max() / z.min())
v["wdx_size_ratio_min"] = float(r.min()); v["wdx_size_ratio_max"] = float(r.max()); sm = des[des.flow_cell.isin(["FC1", "FC4"])].groupby("flow_cell").species_share.min(); v["wdx_smallest_share"] = float(sm.min()); v["wdx_smallest_share_max"] = float(sm.max())
# agreement of the two WarpDemuX models
ag = pd.read_csv(mm.TAB + "/T72_wdx_model_agreement.tsv", sep="\t")
for _, x in ag.iterrows(): v[f"same_barcode_{x.setting.replace('-', '_')}"] = float(x.same_barcode_pct_of_both)
rr = rec[rec.setting == "published"]
for m in mm.MODELS: v[f"recovery_published_{m}_min"] = float(rr[rr.model == m].recovery.min()); v[f"recovery_published_{m}_max"] = float(rr[rr.model == m].recovery.max())
# depth: shortfalls
dp = pd.read_csv(mm.TAB + "/T67_spikein_depth.tsv", sep="\t")
for size in (5000, 10000, 20000, 40000):
    x = dp[(dp.rule == "abundance-corrected") & (dp.target == 99.0) & (dp["size"] == size)]; v[f"depth_{size}_short_pct"] = float(x.short_gt_0p25_pct.mean())
bt = pd.read_csv(mm.TAB + "/T66_calibration_bootstrap.tsv", sep="\t"); x = bt[(bt.rule == "abundance-corrected") & (bt.source == "own run") & (bt.target == 99.0)]
for fc in ("FC1", "FC4"): v[f"boot_short_pct_{fc}"] = float(x[x.fc == fc].short_gt_0p25_pct.mean())
mm.register("more", v, "a12_more_numbers.py")
# small tables for numbers that had none
keys = [k for k in n if k.startswith(("qc.errshare", "qc.removed_median", "qc.kept_median", "extra.abundance_corr", "extra.between_runs", "extra.dev_"))]
pd.DataFrame([dict(key=k, value=n[k]["value"], source=n[k]["source"]) for k in sorted(keys)]).to_csv(mm.TAB + "/T98_numbers_without_other_table.tsv", sep="\t", index=False)
print(t1.round(2).to_string(index=False)); print({k: (round(x, 2) if isinstance(x, float) else x) for k, x in v.items() if k.startswith(("ivt_share", "st", "wdx", "thin_f5", "same", "depth", "boot"))})

# derived values used in the Discussion and elsewhere
n = json.load(open(mm.NUMBERS)); g = lambda k: n[k]["value"]; v = {}
qf = pd.read_csv(mm.TAB + "/T95_quality_prefilter.tsv", sep="\t")
for m in mm.MODELS:
    a = qf[(qf.model == m) & (qf.min_read_quality == 0)].set_index("fc"); b = qf[(qf.model == m) & (qf.min_read_quality == 15)].set_index("fc")
    v[f"qfilter_{m}_precision_gain_min"] = float((b.precision - a.precision).min()); v[f"qfilter_{m}_precision_gain_max"] = float((b.precision - a.precision).max())
    v[f"qfilter_{m}_correct_loss_min"] = float((a.correct_pct_of_all - b.correct_pct_of_all).min()); v[f"qfilter_{m}_correct_loss_max"] = float((a.correct_pct_of_all - b.correct_pct_of_all).max())
rs = [g(f"qc.readshare_removed_{m}_{fc}") for m in mm.MODELS for fc in mm.RUNS[m]]; v["removed_share_min"] = min(rs); v["removed_share_max"] = max(rs)
pt = pd.read_csv(mm.TAB + "/T51_operating_points.tsv", sep="\t"); x = pt[(pt.model == "WDX4") & (pt.scope == "species") & pt.setting.isin(["original 99%", "original 99.5%", "original 99.9%"])]
v["wdx4_tiers_max_abs_from_curve"] = float(x.above_single_cutoff_curve.abs().max())
w = per[per.model.isin(["WDX4", "WDX10"]) & (per.rule == "abundance-corrected") & (per.source == "own run") & per.target.isin([99.0, 99.5])]
v["abundance_corrected_below_target"] = int((w.deviation < 0).sum()); v["abundance_corrected_cutoff_zero_over"] = int(((w.deviation > 0.25) & (w.cutoff == 0)).sum())
w9 = per[per.model.isin(["WDX4", "WDX10"]) & (per.source == "own run") & (per.target == 99.9)]
for rule in ("read-off", "density-weighted", "abundance-corrected"): v[f"below_target_99.9_{rule.replace('-', '_')}"] = int((w9[w9.rule == rule].deviation < 0).sum()); v["n_99.9"] = int(len(w9[w9.rule == rule]))
mm.register("more", v, "a12_more_numbers.py"); print({k: (round(x, 3) if isinstance(x, float) else x) for k, x in v.items()})

# precision over all barcodes at the published settings, for Table 1; read-off at other tolerances; run-level read-off
n = json.load(open(mm.NUMBERS)); g = lambda k: n[k]["value"]; v = {}
al = pd.read_csv(mm.TAB + "/T30_allocation.tsv", sep="\t"); x = al[(al.scope == "species") & (al.setting == "published")]
for m in mm.MODELS: v[f"t1_{m}_published_allbarcodes_min"] = float(x[x.model == m].precision_all_classes.min()); v[f"t1_{m}_published_allbarcodes_max"] = float(x[x.model == m].precision_all_classes.max())
w = per[per.model.isin(["WDX4", "WDX10"]) & (per.rule == "read-off") & (per.source == "own run")]
r99 = w[w.target == 99.0].drop_duplicates(["model", "fc"]); v["read_off_run_precision_99_min"] = float(r99.run_precision.min()); v["read_off_run_precision_99_max"] = float(r99.run_precision.max()); v["read_off_runs_below_99"] = int((r99.run_precision < 99).sum()); v["read_off_runs_n"] = int(len(r99))
mm.register("more", v, "a12_more_numbers.py"); print(v)

# read-off deviation by number of IVT reads: range over sizes, per run
v = {}; dp = pd.read_csv(mm.TAB + "/T67_spikein_depth.tsv", sep="\t")
for fc in ("FC1", "FC4"):
    x = dp[(dp.rule == "read-off") & (dp.target == 99.0) & (dp.fc == fc)].groupby("size").mean_abs_dev.mean(); v[f"depth_read_off_99_{fc}_min"] = float(x.min()); v[f"depth_read_off_99_{fc}_max"] = float(x.max())
mm.register("more", v, "a12_more_numbers.py"); print(v)

# thinned libraries: what the conservative version returned in the cases in which the rule fell short
v = {}; rows = []
for tag in ("", "_ivt_thinned"):
    c = pd.read_csv(mm.TAB + f"/T80b_composition_shift_by_combination{tag}.tsv", sep="\t"); kc = ["target", "factor", "model", "fc", "rare_sample"]
    a = c[c.rule == "abundance-corrected"].set_index(kc); b = c[c.rule == "conservative"].set_index(kc).reindex(a.index)
    x = pd.DataFrame(dict(rule_short=a.dev < -0.25, cons_returned=b.cutoff_returned.astype(bool), cons_short=b.cutoff_returned.astype(bool) & (b.dev < -0.25))).reset_index()
    for (T, f), g_ in x.groupby(["target", "factor"], sort=False):
        r_ = dict(ivt_reads="thinned" if tag else "unchanged", target=T, share_pct="as sequenced" if f == 0 else f"{f:g}", cases=len(g_), rule_short=int(g_.rule_short.sum()),
                  of_these_no_conservative_cutoff=int((g_.rule_short & ~g_.cons_returned).sum()), of_these_conservative_short=int((g_.rule_short & g_.cons_short).sum()),
                  of_these_conservative_met=int((g_.rule_short & g_.cons_returned & ~g_.cons_short).sum()), rule_met=int((~g_.rule_short).sum()), of_these_no_conservative_cutoff_2=int((~g_.rule_short & ~g_.cons_returned).sum()))
        rows.append(r_)
        if not tag:
            for k_ in ("rule_short", "of_these_no_conservative_cutoff", "of_these_conservative_short", "of_these_conservative_met"): v[f"cross_{T:g}_f{f:g}_{k_}"] = r_[k_]
            v[f"cross_{T:g}_f{f:g}_rule_met_no_cutoff"] = r_["of_these_no_conservative_cutoff_2"]
ct = pd.DataFrame(rows).rename(columns={"of_these_no_conservative_cutoff_2": "rule_met_but_no_conservative_cutoff"}); mm.write_table(ct, "T82_conservative_version_by_outcome_of_rule"); print(ct.to_string(index=False))
mm.register("more", v, "a12_more_numbers.py")

# retention and correctly assigned reads with no cutoff, pooled over the two runs of each model (read-weighted)
v = {}; pt = pd.read_csv(mm.TAB + "/T51_operating_points.tsv", sep="\t"); t10 = pd.read_csv(mm.TAB + "/T10_reference_reads.tsv", sep="\t")
nsp = t10[t10.scope == "species"].groupby("fc").reads.sum()
for m in mm.MODELS:
    x = pt[(pt.model == m) & (pt.scope == "species") & (pt.setting == "no cutoff")].set_index("fc"); w = nsp.reindex(x.index)
    v[f"max_retention_pooled_{m}"] = float((x.retention * w).sum() / w.sum()); v[f"max_recall_pooled_{m}"] = float((x.recall * w).sum() / w.sum())
v["max_retention_pooled_gap_WDX4_SeqTagger"] = v["max_retention_pooled_WDX4"] - v["max_retention_pooled_SeqTagger"]; v["max_recall_pooled_gap_WDX4_SeqTagger"] = v["max_recall_pooled_WDX4"] - v["max_recall_pooled_SeqTagger"]
mm.register("more", v, "a12_more_numbers.py"); print({k: round(x, 3) for k, x in v.items()})
