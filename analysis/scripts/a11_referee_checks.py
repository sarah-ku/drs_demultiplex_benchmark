"""Additional analyses and checks.
 1. Do misassignment rates follow the barcode pair or the species pair?  (rules out mislabelling between species)
 2. The rule evaluated as a user would apply it: sample sizes from ALL reads that are not IVT reads.
 3. Signed error of each rule per sample (bias).
 4. Precision by aligned fraction of the read, and at different thresholds on the aligned fraction.
 5. Effect of removing reads of low quality before demultiplexing.
 6. Shortfalls at a tolerance of 0.10 points; overshoot.
 7. Number of reads split by the basecaller.
Outputs: tables/T95_*.tsv"""
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.csv as pv, pyarrow.compute as pc
import mm_common as mm, mm_calib as mc
cubes = mm.load_cubes(); H, HALL, N = cubes["H"], cubes["HALL"], cubes["N"]; v = {}
per = pd.read_csv(mm.TAB + "/T60_calibration_per_sample.tsv", sep="\t")

# ---------------------------------------------------------------- 1. barcode pair or species pair
rows = []
for model in ("WDX4", "WDX10", "SeqTagger"):
    f1, f2 = mm.RUNS[model]
    for scope in ("IVT", "species"):
        R = {fc: H[(model, fc, scope)][:, :4, :].sum(-1) / N[(fc, scope)][:, None] for fc in (f1, f2)}
        for a in range(4):
            for b in range(4):
                if a == b: continue
                sa, sb = mm.SPECIES_AT[f1][a], mm.SPECIES_AT[f1][b]                    # species carried by a and b in run 1
                a2, b2 = mm.DESIGN[f2][sa], mm.DESIGN[f2][sb]                        # barcodes carrying the same species in run 2
                rows.append(dict(model=model, scope=scope, true_index=a, called_index=b, true_species_run1=sa, called_species_run1=sb, rate_run1=100 * R[f1][a, b],
                                 rate_run2_same_barcode_pair=100 * R[f2][a, b], rate_run2_same_species_pair=100 * R[f2][a2, b2]))
bp = pd.DataFrame(rows); mm.write_table(bp, "T95_rates_barcode_pair_or_species_pair")
for (model, scope), g in bp.groupby(["model", "scope"]):
    l1 = np.log(g.rate_run1); v[f"pair_{model}_{scope}_r_barcode"] = float(np.corrcoef(l1, np.log(g.rate_run2_same_barcode_pair))[0, 1]); v[f"pair_{model}_{scope}_r_species"] = float(np.corrcoef(l1, np.log(g.rate_run2_same_species_pair))[0, 1])
for scope in ("IVT", "species"):
    g = bp[(bp.scope == scope) & bp.model.isin(["WDX4", "WDX10"])]
    v[f"pair_wdx_{scope}_r_barcode_min"] = min(v[f"pair_{m}_{scope}_r_barcode"] for m in ("WDX4", "WDX10")); v[f"pair_wdx_{scope}_r_barcode_max"] = max(v[f"pair_{m}_{scope}_r_barcode"] for m in ("WDX4", "WDX10"))
    v[f"pair_wdx_{scope}_r_species_min"] = min(v[f"pair_{m}_{scope}_r_species"] for m in ("WDX4", "WDX10")); v[f"pair_wdx_{scope}_r_species_max"] = max(v[f"pair_{m}_{scope}_r_species"] for m in ("WDX4", "WDX10"))
# human <-> mouse: species rate over IVT rate for the two directions
ra = pd.read_csv(mm.TAB + "/T65_rate_agreement.tsv", sep="\t"); ra = ra[(ra.source == "own run") & (ra.cutoff == 0) & ~ra.on_target].copy()
ra["true_sp"] = [mm.SPECIES_AT[f][a] for f, a in zip(ra.fc, ra.true)]; ra["called_sp"] = [mm.SPECIES_AT[f][b] for f, b in zip(ra.fc, ra.called)]; ra["ratio"] = ra.species_rate / ra.ivt_rate
hm = ra[ra.true_sp.isin(["HSAP", "MMUS"]) & ra.called_sp.isin(["HSAP", "MMUS"])]; ot = ra[~(ra.true_sp.isin(["HSAP", "MMUS"]) & ra.called_sp.isin(["HSAP", "MMUS"]))]
v["human_mouse_ratio_median"] = float(hm.ratio.median()); v["human_mouse_ratio_min"] = float(hm.ratio.min()); v["human_mouse_ratio_max"] = float(hm.ratio.max()); v["human_mouse_n"] = int(len(hm)); v["other_pairs_ratio_median"] = float(ot.ratio.median())
v["rates_within_1p25"] = int(((ra.ratio > 1 / 1.25) & (ra.ratio < 1.25)).sum()); v["rates_ratio_min"] = float(ra.ratio.min()); v["rates_ratio_max"] = float(ra.ratio.max()); v["rates_n"] = int(len(ra))
w = ra.loc[ra.ratio.idxmax()]; v["rates_largest_case"] = f"{mm.SPECIES_COMMON[w.true_sp]} reads assigned to the barcode of the {mm.SPECIES_COMMON[w.called_sp]} sample, {w.model}, {w.fc}"
v["rates_rms_log"] = float(np.sqrt(np.mean(np.log(ra.ratio) ** 2))); v["rates_rms_log_sampling"] = float(np.sqrt(np.mean(1 / ra.ivt_reads))); v["rates_min_ivt_reads"] = int(ra.ivt_reads.min())
on = pd.read_csv(mm.TAB + "/T65_rate_agreement.tsv", sep="\t"); on = on[(on.source == "own run") & (on.cutoff == 0) & on.on_target].copy(); on["sp"] = [mm.SPECIES_AT[f][a] for f, a in zip(on.fc, on.true)]; on["diff"] = on.species_rate - on.ivt_rate
for sp in mm.SPECIES: v[f"ontarget_diff_{sp}_min"] = float(on[on.sp == sp]["diff"].min()); v[f"ontarget_diff_{sp}_max"] = float(on[on.sp == sp]["diff"].max())

# ---------------------------------------------------------------- 2. the rule as a user would apply it
rows = []
for model in ("WDX4", "WDX10"):
    D = mc.Data(cubes, model); D.calls_override = {}
    for fc in D.runs:
        all_calls = HALL[(model, fc)][:4].sum(1).astype(float); ivt_calls = H[(model, fc, "IVT")][:, :4, :].sum((0, 2)).astype(float)
        D.calls_override[fc] = all_calls - ivt_calls                                  # every read that is not an IVT reference read
        v[f"allreads_{model}_{fc}_calls_vs_species_ref"] = float((all_calls - ivt_calls).sum() / D.species_calls(fc).sum())
    for fc in D.runs:
        for how, off, name in (("matrix", "observed", "simple"), ("matrix", "plus1", "conservative")):
            P, Gd = mc.predict(D, fc, "abundance-corrected", "own run", abundance=how, offtarget=off)
            for T in (99.0, 99.5):
                ev = mc.evaluate(D, fc, mc.select(P, Gd, T))
                for b in range(4): rows.append(dict(model=model, fc=fc, version=name, target=T, panel_index=b, sample=mm.SPECIES_AT[fc][b], achieved=ev["precision"][b], deviation=ev["precision"][b] - T))
ar = pd.DataFrame(rows); mm.write_table(ar, "T95_rule_with_sizes_from_all_reads")
for name, g in ar.groupby("version"):
    v[f"allreads_{name}_mean_abs_dev"] = float(g.groupby(["model", "target"]).deviation.apply(lambda x: np.mean(np.abs(x))).mean()); v[f"allreads_{name}_short_0p25"] = int((g.deviation < -0.25).sum())
    v[f"allreads_{name}_short_0p10"] = int((g.deviation < -0.10).sum()); v[f"allreads_{name}_worst"] = float(g.deviation.min()); v[f"allreads_{name}_n"] = int(len(g))

# ---------------------------------------------------------------- 3. signed error and tolerances
w = per[per.model.isin(["WDX4", "WDX10"]) & (per.source == "own run") & per.target.isin([99.0, 99.5])]
for rule in ("read-off", "density-weighted", "abundance-corrected"):
    g = w[w.rule == rule]; k = rule.replace("-", "_")
    v[f"{k}_short_0p10"] = int((g.deviation < -0.10).sum()); v[f"{k}_over_0p25"] = int((g.deviation > 0.25).sum()); v[f"{k}_largest_over"] = float(g.deviation.max()); v[f"{k}_largest_short"] = float(g.deviation.min())
    v[f"{k}_outside_0p25_either_side"] = int((g.deviation.abs() > 0.25).sum()); v[f"{k}_mean_signed"] = float(g.deviation.mean()); v[f"{k}_n"] = int(len(g))
    for sp in mm.SPECIES:
        x = g[g["sample"] == sp]; v[f"{k}_signed_{sp}_mean"] = float(x.deviation.mean()); v[f"{k}_signed_{sp}_min"] = float(x.deviation.min()); v[f"{k}_signed_{sp}_max"] = float(x.deviation.max())
ts7 = pd.read_csv(mm.TAB + "/TS7_prediction_error_all_cutoffs.tsv", sep="\t"); g = ts7[ts7.rule == "abundance-corrected"]
for sp in mm.SPECIES:
    x = g[g["sample"] == sp]; v[f"allcut_signed_{sp}_min"] = float(x.mean_signed.min()); v[f"allcut_signed_{sp}_max"] = float(x.mean_signed.max())

# ---------------------------------------------------------------- 4. aligned fraction
d = mm.load(["fc", "scope", "ref", "ref_aln80", "mapq", "exp", "rlen", "alen", "qs", "st_call", "st_q", "w4_def", "w10_def"])
d = d[(d.scope == "species") & (d.mapq >= 60)].reset_index(drop=True)
frac = np.where(d.rlen > 0, d.alen / np.maximum(d.rlen, 1), 0.0); exp = d.exp.to_numpy(); fcv = d.fc.astype(str).to_numpy()
call = {"SeqTagger": np.where((d.st_call >= 0) & (d.st_q >= 50), d.st_call, -1), "WDX4": d.w4_def.to_numpy(), "WDX10": d.w10_def.to_numpy()}
BINS = [0, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0001]; LAB = ["<50", "50–60", "60–70", "70–80", "80–90", "90–95", "≥95"]; rows, thr = [], []
for model in mm.MODELS:
    c = call[model]
    for fc in mm.RUNS[model]:
        m = fcv == fc; inp = c >= 0; cor = c == exp; bi = np.digitize(frac, BINS) - 1
        for k, lab in enumerate(LAB):
            s_ = m & (bi == k); rows.append(dict(model=model, fc=fc, aligned_pct=lab, reads=int(s_.sum()), share_of_reads=100 * s_.sum() / m.sum(), retention=100 * (s_ & inp).sum() / s_.sum(), precision=100 * (s_ & cor).sum() / (s_ & inp).sum()))
        for t in (0.0, 0.5, 0.7, 0.8, 0.9, 0.95):
            s_ = m & (frac >= t); thr.append(dict(model=model, fc=fc, min_aligned_pct=100 * t, reads=int(s_.sum()), kept_pct=100 * s_.sum() / m.sum(), retention=100 * (s_ & inp).sum() / s_.sum(), precision=100 * (s_ & cor).sum() / (s_ & inp).sum()))
af = pd.DataFrame(rows); at = pd.DataFrame(thr); mm.write_table(af, "T95_precision_by_aligned_fraction"); mm.write_table(at, "T95_precision_by_aligned_threshold")
# share of reads, and of apparent misassignments, contributed by the reads that the 80% rule removes
refm = d.ref_aln80.to_numpy(); qv = {}; rows_e = []          # the 80% rule by name
for model in mm.MODELS:
    c = call[model]
    for fc in mm.RUNS[model]:
        b_ = fcv == fc; err = b_ & (c >= 0) & (c != exp)
        qv[f"errshare_removed_{model}_{fc}"] = float(100 * (err & ~refm).sum() / err.sum()); qv[f"readshare_removed_{model}_{fc}"] = float(100 * (b_ & ~refm).sum() / b_.sum())
        rows_e.append(dict(model=model, fc=fc, reads_mapq60=int(b_.sum()), reads_removed=int((b_ & ~refm).sum()), share_of_reads_removed=qv[f"readshare_removed_{model}_{fc}"],
                           misassigned=int(err.sum()), misassigned_among_removed=int((err & ~refm).sum()), share_of_misassigned_from_removed=qv[f"errshare_removed_{model}_{fc}"]))
    qv[f"errshare_removed_{model}_min"] = min(qv[f"errshare_removed_{model}_{fc}"] for fc in mm.RUNS[model]); qv[f"errshare_removed_{model}_max"] = max(qv[f"errshare_removed_{model}_{fc}"] for fc in mm.RUNS[model])
qv["removed_median_aligned_fraction"] = float(np.median(frac[~refm])); qv["kept_median_aligned_fraction"] = float(np.median(frac[refm]))
mm.write_table(pd.DataFrame(rows_e), "T95_errors_from_removed_reads"); mm.register("qc", qv, "a11_referee_checks.py")
for model in mm.MODELS:
    for t in (0, 50, 70, 80, 90, 95):
        g = at[(at.model == model) & (at.min_aligned_pct == t)]; v[f"aligned_{model}_min{t}_precision_min"] = float(g.precision.min()); v[f"aligned_{model}_min{t}_precision_max"] = float(g.precision.max()); v[f"aligned_min{t}_kept_min"] = float(at[at.min_aligned_pct == t].kept_pct.min()); v[f"aligned_min{t}_kept_max"] = float(at[at.min_aligned_pct == t].kept_pct.max())
    for k, lab in enumerate(LAB):
        g = af[(af.model == model) & (af.aligned_pct == lab)]; v[f"aligned_{model}_bin{k}_precision_min"] = float(g.precision.min()); v[f"aligned_{model}_bin{k}_precision_max"] = float(g.precision.max())

# ---------------------------------------------------------------- 5. removing reads of low quality before demultiplexing
d2 = d[d.ref.to_numpy()]; q = d2.qs.to_numpy(); e2 = d2.exp.to_numpy(); f2 = d2.fc.astype(str).to_numpy(); rows = []
c2 = {"SeqTagger": np.where((d2.st_call >= 0) & (d2.st_q >= 50), d2.st_call, -1), "WDX4": d2.w4_def.to_numpy(), "WDX10": d2.w10_def.to_numpy()}
for model in mm.MODELS:
    for fc in mm.RUNS[model]:
        m = f2 == fc
        for qmin in (0, 10, 15):
            s_ = m & (q >= qmin); inp = c2[model] >= 0; cor = c2[model] == e2
            rows.append(dict(model=model, fc=fc, min_read_quality=qmin, reads_kept_pct=100 * s_.sum() / m.sum(), precision=100 * (s_ & cor).sum() / (s_ & inp).sum(), correct_pct_of_all=100 * (s_ & cor).sum() / m.sum(), retention_of_all=100 * (s_ & inp).sum() / m.sum()))
qf = pd.DataFrame(rows); mm.write_table(qf, "T95_quality_prefilter")
for model in mm.MODELS:
    for qmin in (0, 10, 15):
        g = qf[(qf.model == model) & (qf.min_read_quality == qmin)]
        for c_ in ("precision", "correct_pct_of_all", "reads_kept_pct"): v[f"qfilter_{model}_q{qmin}_{c_}_min"] = float(g[c_].min()); v[f"qfilter_{model}_q{qmin}_{c_}_max"] = float(g[c_].max())
del d, d2

# ---------------------------------------------------------------- 7. reads split by the basecaller
t = pv.read_csv(mm.MASTER, parse_options=pv.ParseOptions(delimiter="\t"), convert_options=pv.ConvertOptions(include_columns=["parent_read_id", "read_id"], column_types={"parent_read_id": pa.string(), "read_id": pa.string()}, null_values=[""], strings_can_be_null=True))
p_ = t["parent_read_id"]; has = pc.and_(pc.is_valid(p_), pc.not_equal(pc.fill_null(p_, ""), pc.fill_null(t["read_id"], "")))
v["split_reads"] = int(pc.sum(pc.fill_null(has, False)).as_py()); v["split_reads_pct"] = float(100 * v["split_reads"] / t.num_rows); v["parent_id_present"] = int(t.num_rows - p_.null_count)
mm.register("ref", v, "a11_referee_checks.py")
pd.set_option("display.width", 250)
print({k: (round(x, 3) if isinstance(x, float) else x) for k, x in v.items() if k.startswith(("pair_wdx", "human_mouse", "other_pairs", "rates_", "allreads_", "split", "parent", "abundance_corrected_", "allcut_signed", "ontarget"))})
print(at.pivot_table(index="min_aligned_pct", columns=["model", "fc"], values="precision").round(3).to_string())
print(af.pivot_table(index="aligned_pct", columns=["model", "fc"], values="precision").reindex(LAB).round(2).to_string())
print(qf.round(3).to_string(index=False))
