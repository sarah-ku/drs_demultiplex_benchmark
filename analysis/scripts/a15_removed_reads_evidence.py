"""Evidence on the reads that the alignment requirement removes (species reads with MAPQ >= 60 but less than 80% of the
read aligned): their barcode scores, where their assignments go at the published settings, and whether the errors among
them follow the barcode pair (as genuine miscalls do) or the abundance of the other samples (as reads of two molecules do).
Outputs: tables/T98_removed_reads.tsv, tables/T98_removed_reads_destinations.tsv; register prefix chim."""
import numpy as np, pandas as pd, pyarrow.parquet as pq
import mm_common as mm
cols = ["fc", "scope", "exp", "mapq", "rlen", "alen", "qs", "ref_aln80", "st_call", "st_q_raw", "st_idx", "w4_def", "w4_defconf", "w10_def", "w10_defconf"]
d = mm.load(cols)                                                                      # the 80% rule by name: this analysis is about that rule
d = d[(d.scope == "species") & (d.mapq >= 60)].copy(); d["removed"] = ~d.ref_aln80.astype(bool)
des = pd.read_csv(mm.TAB + "/T11_design.tsv", sep="\t"); share = {(r.flow_cell, r.species): r.species_share for r in des.itertuples()}
CALL = {"SeqTagger": "st_call", "WDX4": "w4_def", "WDX10": "w10_def"}; SCORE = {"SeqTagger": "st_q_raw", "WDX4": "w4_defconf", "WDX10": "w10_defconf"}
rows, drows, v = [], [], {}
for model in mm.MODELS:
    for fc in mm.RUNS[model]:
        x = d[d.fc == fc]
        for name, m in (("removed", x.removed), ("kept", ~x.removed)):
            y = x[m]; c = y[CALL[model]].to_numpy(); e = y.exp.to_numpy(); n = len(y)
            assigned = c != -1; na = int(assigned.sum()); correct = int((c == e).sum()); unused = int((c == -2).sum()); other = na - correct - unused; errs = other + unused
            sc = y[SCORE[model]].to_numpy()
            r = dict(model=model, fc=fc, reads=name, n=n, assigned=na, correct_pct=100 * correct / na, other_loaded_pct=100 * other / na, unused_pct=100 * unused / na,
                     errors_to_loaded_pct=100 * other / max(errs, 1), no_call_pct=100 * (c == -1).mean(), median_read_quality=float(np.nanmedian(y.qs)), median_read_length=float(np.median(y.rlen)),
                     median_barcode_score=float(np.nanmedian(sc[c >= 0])) if (c >= 0).any() else np.nan)
            rows.append(r)
            for k_ in ("other_loaded_pct", "unused_pct", "errors_to_loaded_pct", "no_call_pct", "median_barcode_score", "median_read_quality"):
                v[f"{model}_{name}_{k_}_{fc}"] = r[k_]
            # destinations of the errors to loaded barcodes, against the abundance of the destination sample
            w = y[(c >= 0) & (c != e)]
            if len(w):
                tab = pd.crosstab(w.exp, w[CALL[model]])
                for o in tab.index:
                    rr = tab.loc[o] / tab.loc[o].sum()
                    for dst, val in rr.items():
                        others = [s_ for s_ in range(4) if s_ != o]; ab = share[(fc, mm.SPECIES_AT[fc][dst])] / sum(share[(fc, mm.SPECIES_AT[fc][s_])] for s_ in others)
                        drows.append(dict(model=model, fc=fc, reads=name, origin=mm.SPECIES_AT[fc][o], destination=mm.SPECIES_AT[fc][dst], errors=int(tab.loc[o, dst]), share_of_origin_errors=100 * val, abundance_share_among_other_samples=100 * ab))
t = pd.DataFrame(rows); mm.write_table(t, "T98_removed_reads"); dt = pd.DataFrame(drows); mm.write_table(dt, "T98_removed_reads_destinations")
for model in mm.MODELS:
    for name in ("removed", "kept"):
        g = t[(t.model == model) & (t.reads == name)]
        for k_ in ("other_loaded_pct", "unused_pct", "errors_to_loaded_pct", "no_call_pct", "median_barcode_score", "median_read_quality"):
            v[f"{model}_{name}_{k_}_min"] = float(g[k_].min()); v[f"{model}_{name}_{k_}_max"] = float(g[k_].max())
    a = t[(t.model == model) & (t.reads == "removed")].set_index("fc"); b = t[(t.model == model) & (t.reads == "kept")].set_index("fc")
    ratio = a.other_loaded_pct / b.other_loaded_pct; v[f"{model}_other_loaded_ratio_min"] = float(ratio.min()); v[f"{model}_other_loaded_ratio_max"] = float(ratio.max())
    if model != "WDX4":
        ru = a.unused_pct / b.unused_pct; v[f"{model}_unused_ratio_min"] = float(ru.min()); v[f"{model}_unused_ratio_max"] = float(ru.max())
# correlation of destination share with abundance, per model/run/set, and the share received by the most abundant other sample
crow = []
for (model, fc, name), g in dt.groupby(["model", "fc", "reads"], sort=False):
    rho = np.corrcoef(g.abundance_share_among_other_samples, g.share_of_origin_errors)[0, 1]
    top = g.sort_values("abundance_share_among_other_samples", ascending=False).groupby("origin").head(1)
    crow.append(dict(model=model, fc=fc, reads=name, pearson_destination_vs_abundance=rho, errors=int(g.errors.sum()), mean_share_to_most_abundant_other=float(top.share_of_origin_errors.mean())))
cr = pd.DataFrame(crow); mm.write_table(cr, "T98_removed_reads_destination_correlation")
for name in ("removed", "kept"):
    g = cr[cr.reads == name]; v[f"dest_corr_{name}_min"] = float(g.pearson_destination_vs_abundance.min()); v[f"dest_corr_{name}_max"] = float(g.pearson_destination_vs_abundance.max())
    v[f"dest_to_most_abundant_{name}_min"] = float(g.mean_share_to_most_abundant_other.min()); v[f"dest_to_most_abundant_{name}_max"] = float(g.mean_share_to_most_abundant_other.max())

# barcode-score histograms of assigned reads, removed against kept, for the figure
hrows = []
for model in mm.MODELS:
    edges = np.arange(30, 86, 1.0) if model == "SeqTagger" else np.arange(0, 1.0001, 0.02)
    for fc in mm.RUNS[model]:
        x = d[d.fc == fc]
        for name, m in (("removed", x.removed), ("kept", ~x.removed)):
            y = x[m]; c = y[CALL[model]].to_numpy(); sc = y[SCORE[model]].to_numpy(); sc = sc[c >= 0]; sc = sc[~np.isnan(sc)]
            h, _ = np.histogram(sc, bins=edges); h = 100 * h / max(h.sum(), 1)
            for lo, val in zip(edges[:-1], h): hrows.append(dict(model=model, fc=fc, reads=name, bin_lower=lo, share_pct=val))
mm.write_table(pd.DataFrame(hrows), "T98_removed_reads_score_histograms")
mm.register("chim", v, "a15_removed_reads_evidence.py")
pd.set_option("display.width", 250); print(t.round(2).to_string(index=False)); print(cr.round(2).to_string(index=False))
