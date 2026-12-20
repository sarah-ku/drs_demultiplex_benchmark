"""Further checks.
 1. Calibration under the five definitions of the reference set (any primary alignment; MAPQ >= 60; MAPQ >= 60 with at least
    80, 90 or 95% of the read aligned). The build's own set (MM_REF) is marked as primary.
 2. Share of each sample's assigned reads that are reference reads (why sizes from all reads differ).
 3. Read quality of the reads that the alignment requirement removes.
 4. Signed difference between predicted and achieved precision, per sample, over all cutoffs.
 5. Correlation coefficients behind the comparison of barcode pairs and species pairs, all three models.
 6. The two cases nearest to the tolerance, under resampling.
Outputs: tables/T96_*.tsv"""
import numpy as np, pandas as pd
import mm_common as mm, mm_calib as mc
v = {}
cols = ["fc", "scope_primary", "exp_primary", "scope_adapter", "exp_adapter", "ref_adapter", "scope_seg3", "exp_seg3", "ref_seg3", "mapq", "rlen", "alen", "qs", "ref"] + [f"{t}_{k}" for t in ("w4", "w10") for k in ("has", "arg", "conf", "p1", "prej")]
d = mm.load(cols, fcs=["FC1", "FC4"]); d = d[d.scope_primary.isin(["species", "IVT"]) | d.ref_adapter | d.ref_seg3].reset_index(drop=True)          # every mapped read; each reference set selects below
frac = np.where(d.rlen > 0, d.alen / np.maximum(d.rlen, 1), 0.0); mq60 = d.mapq.to_numpy() >= 60; num2idx = np.full(64, -1); num2idx[mm.WDX_BC] = np.arange(4)
fcv = d.fc.astype(str).to_numpy(); sc_p = d.scope_primary.astype(str).to_numpy(); exp_p = d.exp_primary.to_numpy().astype(int); sc_a = d.scope_adapter.astype(str).to_numpy(); exp_a = d.exp_adapter.to_numpy().astype(int); sc_3 = d.scope_seg3.astype(str).to_numpy(); exp_3 = d.exp_seg3.to_numpy().astype(int)

# ------------------------------------------------ 1. calibration under the five reference sets
mapped_p = np.isin(sc_p, ["species", "IVT"])
VARIANTS = [("nofilter", 0, np.nan, mapped_p, exp_p, sc_p), ("mapq60", 60, 0.0, mapped_p & mq60, exp_p, sc_p), ("aln80", 60, 80.0, mapped_p & mq60 & (frac >= 0.8), exp_p, sc_p), ("aln90", 60, 90.0, mapped_p & mq60 & (frac >= 0.9), exp_p, sc_p),
            ("aln95", 60, 95.0, mapped_p & mq60 & (frac >= 0.95), exp_p, sc_p), ("adapter", 60, np.nan, d.ref_adapter.to_numpy().astype(bool), exp_a, sc_a),     # set 6: the adapter-proximal labels
            ("seg3", 60, np.nan, d.ref_seg3.to_numpy().astype(bool), exp_3, sc_3)]        # set 7: 3'-segment confident mapping, no remainder rule
rows = []
for sname, min_mapq, amin_pct, keep, exp, sc in VARIANTS:
    cubes = {"H": {}, "N": {}}
    for fc in ("FC1", "FC4"):
        for name in ("species", "IVT"):
            m = keep & (fcv == fc) & (sc == name); cubes["N"][(fc, name)] = np.bincount(exp[m], minlength=4).astype(np.int64)
    for model, tag in mm.TAG.items():
        arg = d[f"{tag}_arg"].to_numpy().astype(int); conf = d[f"{tag}_conf"].to_numpy()
        usable = d[f"{tag}_has"].to_numpy() & (arg >= 0) & (d[f"{tag}_p1"].to_numpy() > d[f"{tag}_prej"].to_numpy()) & ~np.isnan(conf)
        called = np.where(usable, num2idx[np.clip(arg, 0, 63)], -1); b = np.clip(np.round(np.nan_to_num(conf) * 1000).astype(int), 0, 1000)
        for fc in ("FC1", "FC4"):
            for name in ("species", "IVT"):
                m = keep & (fcv == fc) & (sc == name) & (called >= 0); cube = np.zeros((4, 5, 1001), dtype=np.int64); np.add.at(cube, (exp[m], called[m], b[m]), 1); cubes["H"][(model, fc, name)] = cube
    for model in ("WDX4", "WDX10"):
        D = mc.Data(cubes, model)
        for fc in D.runs:
            for rule in ("read-off", "abundance-corrected"):
                P, Gd = mc.predict(D, fc, rule, "own run")
                for T in (99.0, 99.5):
                    ev = mc.evaluate(D, fc, mc.select(P, Gd, T))
                    for bi in range(4): rows.append(dict(reference_set=sname, primary=(sname == mm.REF_SET), min_mapq=min_mapq, min_aligned_pct=amin_pct, model=model, fc=fc, rule=rule, target=T, sample=mm.SPECIES_AT[fc][bi], achieved=ev["precision"][bi], deviation=ev["precision"][bi] - T))
rs = pd.DataFrame(rows); mm.write_table(rs, "T96_calibration_by_reference_set")
su = rs.groupby(["reference_set", "rule"], sort=False).apply(lambda g: pd.Series(dict(primary=bool(g.primary.iloc[0]), min_mapq=int(g.min_mapq.iloc[0]), min_aligned_pct=g.min_aligned_pct.iloc[0], mean_abs_dev=g.groupby(["model", "target"]).deviation.apply(lambda x: np.mean(np.abs(x))).mean(), short_0p25=int((g.deviation < -0.25).sum()),
        short_0p10=int((g.deviation < -0.10).sum()), largest_shortfall=g.deviation.min(), n=len(g))), include_groups=False).reset_index()
mm.write_table(su, "T96_calibration_by_reference_set_summary"); print(su.round(3).to_string(index=False))
for _, x in su.iterrows():
    k = f"refset_{x.reference_set if x.reference_set in ('nofilter', 'adapter', 'seg3') else int(x.min_aligned_pct)}_{x.rule.replace('-', '_')}"; v[f"{k}_mean_abs_dev"] = float(x.mean_abs_dev); v[f"{k}_short_0p25"] = int(x.short_0p25); v[f"{k}_largest_shortfall"] = float(x.largest_shortfall); v[f"{k}_n"] = int(x.n)

# ------------------------------------------------ 3. read quality of removed reads
# all four flow cells; species reads with MAPQ >= 60, removed by the alignment requirement against kept
del d
e = mm.load(["fc", "scope", "mapq", "rlen", "qs", "ref_aln80"]); e = e[(e.scope == "species") & (e.mapq >= 60)]
efc = e.fc.astype(str).to_numpy(); refm = e.ref_aln80.to_numpy().astype(bool); q = e.qs.to_numpy(); L = e.rlen.to_numpy(); rows = []
for name, fcs_ in (("all", mm.FCS), ("WarpDemuX", ["FC1", "FC4"]), ("SeqTagger", ["FC2", "FC3"])):
    m = np.isin(efc, fcs_)
    r_ = dict(flow_cells=name, reads_removed=int((m & ~refm).sum()), reads_kept=int((m & refm).sum()), quality_removed_median=float(np.nanmedian(q[m & ~refm])), quality_kept_median=float(np.nanmedian(q[m & refm])),
              quality_removed_below15_pct=float(100 * np.mean(q[m & ~refm] < 15)), quality_kept_below15_pct=float(100 * np.mean(q[m & refm] < 15)),
              length_removed_median=float(np.median(L[m & ~refm])), length_kept_median=float(np.median(L[m & refm])))
    rows.append(r_)
    for k_, z_ in r_.items():
        if k_ != "flow_cells": v[(k_ if name == "all" else f"{k_}_{name}")] = z_
mm.write_table(pd.DataFrame(rows), "T96_removed_read_properties"); print(pd.DataFrame(rows).round(2).to_string(index=False)); del e

# ------------------------------------------------ 2. share of each sample's assigned reads that are reference reads
a = mm.load(["fc", "scope", "origin", "ref", "w4_def"], fcs=["FC1", "FC4"]); a = a[a.scope == "species"]
g = a.groupby(["fc", "origin"], observed=True).agg(species_mapped_reads=("ref", "size"), reference_reads=("ref", "sum")).reset_index(); g["reference_pct"] = 100 * g.reference_reads / g.species_mapped_reads
mm.write_table(g, "T96_reference_share_by_sample"); print(g.round(1).to_string(index=False))
for sp_ in mm.SPECIES: v[f"reference_pct_{sp_}_min"] = float(g[g.origin == sp_].reference_pct.min()); v[f"reference_pct_{sp_}_max"] = float(g[g.origin == sp_].reference_pct.max())
v["reference_pct_min"] = float(g.reference_pct.min()); v["reference_pct_max"] = float(g.reference_pct.max()); del a

# ------------------------------------------------ 4. signed difference per sample over all cutoffs
ts7 = pd.read_csv(mm.TAB + "/TS7_prediction_error_all_cutoffs.tsv", sep="\t"); x = ts7[ts7.rule == "abundance-corrected"]
for sp_ in mm.SPECIES:
    y = x[x["sample"] == sp_]; v[f"signed_{sp_}_min"] = float(y.mean_signed.min()); v[f"signed_{sp_}_max"] = float(y.mean_signed.max()); v[f"maxabs_{sp_}_max"] = float(y.max_abs.max())
h4 = x[(x["sample"] == "HSAP") & (x.fc == "FC4")]; v["signed_HSAP_FC4_min"] = float(h4.mean_signed.min()); v["signed_HSAP_FC4_max"] = float(h4.mean_signed.max()); v["maxabs_HSAP_FC4_min"] = float(h4.max_abs.min()); v["maxabs_HSAP_FC4_max"] = float(h4.max_abs.max())
m4 = x[(x["sample"] == "MMUS") & (x.fc == "FC4") & (x.model == "WDX4")]; v["signed_MMUS_FC4_WDX4"] = float(m4.mean_signed.iloc[0])
v["signed_overall_min"] = float(x.mean_signed.min()); v["signed_overall_max"] = float(x.mean_signed.max()); v["maxabs_overall"] = float(x.max_abs.max())
print(x[["model", "fc", "sample", "mean_signed", "mean_abs", "max_abs"]].round(3).to_string(index=False))

# ------------------------------------------------ 5. correlation coefficients, all models
bp = pd.read_csv(mm.TAB + "/T95_rates_barcode_pair_or_species_pair.tsv", sep="\t"); rows = []
for (model, scope), g_ in bp.groupby(["model", "scope"], sort=False):
    # each coefficient uses the pairs that have a rate above zero in both runs for that comparison
    okb = (g_.rate_run1 > 0) & (g_.rate_run2_same_barcode_pair > 0); oks = (g_.rate_run1 > 0) & (g_.rate_run2_same_species_pair > 0); zb = g_[okb]; zs = g_[oks]
    rows.append(dict(model=model, reads=scope, pairs_same_barcode_pair=int(okb.sum()), pearson_log_same_barcode_pair=float(np.corrcoef(np.log(zb.rate_run1), np.log(zb.rate_run2_same_barcode_pair))[0, 1]),
                     pairs_same_species_pair=int(oks.sum()), pearson_log_same_species_pair=float(np.corrcoef(np.log(zs.rate_run1), np.log(zs.rate_run2_same_species_pair))[0, 1])))
pc = pd.DataFrame(rows); mm.write_table(pc, "T96_pair_correlations"); print(pc.round(3).to_string(index=False))
for _, r_ in pc.iterrows(): v[f"pair_{r_.model}_{r_.reads}_barcode"] = r_.pearson_log_same_barcode_pair; v[f"pair_{r_.model}_{r_.reads}_species"] = r_.pearson_log_same_species_pair; v[f"pair_{r_.model}_{r_.reads}_n"] = int(r_.pairs_same_barcode_pair)
C_ = mm.load_cubes(); H_ = C_["H"] if isinstance(C_, dict) else C_[0]      # SeqTagger IVT reads assigned to another loaded barcode, no cutoff
for fc_ in ("FC2", "FC3"):
    o_ = H_[("SeqTagger", fc_, "IVT")].sum(axis=2)[:, :4].copy(); np.fill_diagonal(o_, 0); v[f"seqt_ivt_misassigned_{fc_}"] = int(o_.sum()); v[f"seqt_ivt_misassigned_pair_max_{fc_}"] = int(o_.max())
v["seqt_ivt_misassigned_pair_max"] = max(v["seqt_ivt_misassigned_pair_max_FC2"], v["seqt_ivt_misassigned_pair_max_FC3"])
ra = pd.read_csv(mm.TAB + "/T65_rate_agreement.tsv", sep="\t"); ra = ra[(ra.source == "own run") & (ra.cutoff == 0) & ~ra.on_target].copy()
ra["true_sp"] = [mm.SPECIES_AT[f][a_] for f, a_ in zip(ra.fc, ra.true)]; ra["called_sp"] = [mm.SPECIES_AT[f][b_] for f, b_ in zip(ra.fc, ra.called)]
hm = ra[ra.true_sp.isin(["HSAP", "MMUS"]) & ra.called_sp.isin(["HSAP", "MMUS"])]; v["human_mouse_ivt_reads_min"] = int(hm.ivt_reads.min()); v["human_mouse_ivt_reads_max"] = int(hm.ivt_reads.max())

# ------------------------------------------------ 6. the two cases nearest to the tolerance
per = pd.read_csv(mm.TAB + "/T60_calibration_per_sample.tsv", sep="\t"); bt = pd.read_csv(mm.TAB + "/T66_calibration_bootstrap.tsv", sep="\t")
w = per[per.model.isin(["WDX4", "WDX10"]) & (per.rule == "abundance-corrected") & (per.source == "own run") & per.target.isin([99.0, 99.5])].sort_values("deviation").head(2)
for i, (_, x_) in enumerate(w.iterrows()):
    b_ = bt[(bt.model == x_.model) & (bt.fc == x_.fc) & (bt.rule == "abundance-corrected") & (bt.source == "own run") & (bt.target == x_.target) & (bt.panel_index == x_.panel_index)].iloc[0]
    v[f"near_{i}_label"] = f"{mm.SPECIES_COMMON[x_['sample']]} on {x_.fc} with {x_.model}"; v[f"near_{i}_deviation"] = float(x_.deviation); v[f"near_{i}_resampled_short_pct"] = float(b_.short_gt_0p25_pct); v[f"near_{i}_achieved"] = float(x_.achieved)
b9 = bt[(bt.rule == "abundance-corrected") & (bt.source == "own run") & (bt.target == 99.0)]; v["resampled_cases_below_5pct"] = int((b9.short_gt_0p25_pct < 5).sum()); v["resampled_cases_never_short"] = int((b9.short_gt_0p25_pct == 0).sum()); v["resampled_cases_n"] = int(len(b9)); v["resampled_short_pct_max"] = float(b9.short_gt_0p25_pct.max())
v["resampled_short_pct_third"] = float(b9.short_gt_0p25_pct.sort_values(ascending=False).iloc[2])
mm.register("chk", v, "a13_further_checks.py"); print({k: (round(z, 3) if isinstance(z, float) else z) for k, z in v.items() if k.startswith(("quality", "length", "near", "resampled", "human_mouse", "reference_pct_m", "signed_H", "signed_M", "maxabs_H", "signed_overall"))})
