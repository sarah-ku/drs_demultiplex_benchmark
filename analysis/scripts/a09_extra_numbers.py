"""Derived numbers quoted in the text that are combinations of existing tables."""
import json, numpy as np, pandas as pd
from scipy.stats import spearmanr
import mm_common as mm
n = json.load(open(mm.NUMBERS)); g = lambda k: n[k]["value"]; v = {}
v["seqt_offpanel_removed_by_filter_pct"] = 100 * (1 - g("offpanel.seqt_offpanel_species_reads_baseq50") / g("offpanel.seqt_offpanel_species_reads_baseq0"))
per = pd.read_csv(mm.TAB + "/T60_calibration_per_sample.tsv", sep="\t"); des = pd.read_csv(mm.TAB + "/T11_design.tsv", sep="\t")
des["log_ratio"] = np.log2(des.species_share / des.IVT_share)
for rule in ("read-off", "density-weighted", "abundance-corrected"):
    for T in (99.0, 99.5):
        x = per[per.model.isin(["WDX4", "WDX10"]) & (per.rule == rule) & (per.source == "own run") & (per.target == T)].merge(des[["flow_cell", "species", "log_ratio", "species_share", "IVT_share"]], left_on=["fc", "sample"], right_on=["flow_cell", "species"])
        r, p = spearmanr(x.log_ratio, x.deviation); k = rule.replace("-", "_")
        v[f"abundance_corr_{k}_{T:g}_spearman"] = float(r); v[f"abundance_corr_{k}_{T:g}_n"] = int(len(x))
        lo = x[x["sample"].isin(["HSAP", "MMUS"])]; hi = x[x["sample"].isin(["ATH", "SCER"])]
        v[f"dev_{k}_{T:g}_human_mouse_mean"] = float(lo.deviation.mean()); v[f"dev_{k}_{T:g}_arabidopsis_yeast_mean"] = float(hi.deviation.mean())
        v[f"dev_{k}_{T:g}_human_mouse_n_below"] = int((lo.deviation < 0).sum()); v[f"dev_{k}_{T:g}_arabidopsis_yeast_n_above"] = int((hi.deviation > 0).sum()); v[f"dev_{k}_{T:g}_group_n"] = int(len(lo))
for sp in mm.SPECIES:
    x = des[des.species == sp]; v[f"species_share_{sp}_min"] = float(x.species_share.min()); v[f"species_share_{sp}_max"] = float(x.species_share.max()); v[f"ivt_share_{sp}_min"] = float(x.IVT_share.min()); v[f"ivt_share_{sp}_max"] = float(x.IVT_share.max())
v["largest_sample_ratio"] = float((des.groupby("flow_cell").species_reference_reads.max() / des.groupby("flow_cell").species_reference_reads.min()).max())
v["smallest_sample_ratio"] = float((des.groupby("flow_cell").species_reference_reads.max() / des.groupby("flow_cell").species_reference_reads.min()).min())
# IVT minus species retention at published settings
for m in mm.MODELS:
    d_ = [g(f"default.{m}_IVT_in_panel_{fc}") - g(f"default.{m}_species_in_panel_{fc}") for fc in mm.RUNS[m]]; v[f"ivt_minus_species_retention_{m}_min"] = float(min(d_)); v[f"ivt_minus_species_retention_{m}_max"] = float(max(d_))
# cutoffs selected (abundance-corrected, own run) for the supplement table
cut = per[per.model.isin(["WDX4", "WDX10"]) & (per.source == "own run") & per.rule.isin(["read-off", "density-weighted", "abundance-corrected"])][["model", "fc", "rule", "target", "barcode", "sample", "cutoff", "predicted", "achieved", "retention_of_sample"]]
mm.write_table(cut, "TS6_selected_cutoffs")
# precision ceiling per model and run: the highest precision any single cutoff reaches with at least 20% retention
cur = pd.read_csv(mm.TAB + "/T50_tool_curves.tsv", sep="\t")
for m in mm.MODELS:
    for fc in mm.RUNS[m]:
        x = cur[(cur.model == m) & (cur.fc == fc) & (cur.scope == "species")]
        for r_ in (50, 25):
            y = x[x.retention >= r_]; v[f"ceiling_{m}_{fc}_ret{r_}"] = float(y.precision.max())
    v[f"ceiling_{m}_ret50_min"] = min(v[f"ceiling_{m}_{fc}_ret50"] for fc in mm.RUNS[m]); v[f"ceiling_{m}_ret50_max"] = max(v[f"ceiling_{m}_{fc}_ret50"] for fc in mm.RUNS[m])
# pooled recall ceilings for the comparison with the draft of the 14th
pt = pd.read_csv(mm.TAB + "/T51_operating_points.tsv", sep="\t"); x = pt[(pt.scope == "species") & (pt.setting == "no cutoff")]
assert len(x) == 6, "expected one no-cutoff row per model and run"
for m in mm.MODELS:
    y = x[x.model == m]; v[f"max_recall_pooled_{m}"] = float(100 * y.correct.sum() / (y.correct / (y.recall / 100)).sum()); v[f"max_recall_{m}_min"] = float(y.recall.min()); v[f"max_recall_{m}_max"] = float(y.recall.max())
    v[f"max_retention_{m}_min"] = float(y.retention.min()); v[f"max_retention_{m}_max"] = float(y.retention.max()); v[f"nofilter_precision_{m}_min"] = float(y.precision.min()); v[f"nofilter_precision_{m}_max"] = float(y.precision.max())
mm.register("extra", v, "a09_extra_numbers.py"); print({k: (round(x, 3) if isinstance(x, float) else x) for k, x in v.items()})

# run-level share of species reference reads assigned correctly, for Table 1
v = {}
yl = pd.read_csv(mm.TAB + "/T70_yield_all_reads.tsv", sep="\t"); yl["correct"] = yl.run_precision * yl.run_retention / 100
for (m, s), x in yl.groupby(["model", "setting"]):
    k = f"{m}_{s.replace('-', '_')}"; v[f"table1_{k}_correct_min"] = float(x.correct.min()); v[f"table1_{k}_correct_max"] = float(x.correct.max())
    v[f"table1_{k}_retention_min"] = float(x.run_retention.min()); v[f"table1_{k}_retention_max"] = float(x.run_retention.max())
w = per[per.model.isin(["WDX4", "WDX10"]) & (per.rule == "abundance-corrected") & (per.source == "own run")].drop_duplicates(["model", "fc", "target"]).copy()
w["correct"] = w.run_precision * w.run_retention / 100
for T, x in w.groupby("target"):
    v[f"table1_wdx_abundance_corrected_{T:g}_correct_min"] = float(x.correct.min()); v[f"table1_wdx_abundance_corrected_{T:g}_correct_max"] = float(x.correct.max())
mm.register("extra", v, "a09_extra_numbers.py"); print({k: round(x, 2) for k, x in v.items()})

# difference between the two runs of one model at matched retention
v = {}; mr = pd.read_csv(mm.TAB + "/T52_precision_at_matched_retention.tsv", sep="\t")
for r_ in (60, 80, 85):
    d_ = {m: float(mr[(mr.model == m) & (mr.retention == r_)].precision.max() - mr[(mr.model == m) & (mr.retention == r_)].precision.min()) for m in mm.MODELS}
    for m, x in d_.items(): v[f"between_runs_{m}_at_{r_}"] = x
    v[f"between_runs_max_at_{r_}"] = max(d_.values())
mm.register("extra", v, "a09_extra_numbers.py"); print({k: round(x, 3) for k, x in v.items()})

# range of the read-off error over all depths of IVT reads
v = {}; dp = pd.read_csv(mm.TAB + "/T67_spikein_depth.tsv", sep="\t")
for T in (99.0, 99.5):
    x = dp[(dp.rule == "read-off") & (dp.target == T)].groupby("size").mean_abs_dev.mean(); v[f"depth_read_off_{T:g}_min"] = float(x.min()); v[f"depth_read_off_{T:g}_max"] = float(x.max())
mm.register("extra", v, "a09_extra_numbers.py"); print(v)
