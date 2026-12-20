"""Label ceiling per barcode under each reference set. For every barcode, the precision of the reads assigned to it at the top of the
score scale: the top tenth of the barcode's assigned reads by score (all tools), and the reads at confidence 1.0 (WarpDemuX).
Errors that survive at the top of the scale are, to a first approximation, reads whose label does not match the molecule the
demultiplexer saw (reads of two molecules), so this is the precision a reference set allows any tool to reach. Species and IVT
reads, both runs, all five reference sets; the build's own set is marked as primary.
Outputs: tables/T87_label_ceiling.tsv; register prefix ceil."""
import numpy as np, pandas as pd
import mm_common as mm
SETS = ["nofilter", "mapq60", "aln80", "aln90", "aln95", "adapter", "seg3"]; COL = {s: ("ref_aln80" if s == "aln80" else mm.REF_COLS[s]) for s in SETS}
cols = ["fc", "scope_primary", "exp_primary", "scope_adapter", "exp_adapter", "scope_seg3", "exp_seg3", "st_call", "st_q"] + list(COL.values()) + [f"{t}_{k}" for t in ("w4", "w10") for k in ("has", "arg", "conf", "p1", "prej")]
d = mm.load(cols)
fcv = d.fc.astype(str).to_numpy(); sc_p = d.scope_primary.astype(str).to_numpy(); exp_p = d.exp_primary.to_numpy().astype(int); sc_a = d.scope_adapter.astype(str).to_numpy(); exp_a = d.exp_adapter.to_numpy().astype(int); sc_3 = d.scope_seg3.astype(str).to_numpy(); exp_3 = d.exp_seg3.to_numpy().astype(int)
num2idx = np.full(64, mm.OFF); num2idx[mm.WDX_BC] = np.arange(4)
calls = {}
for model, tag in mm.TAG.items():
    arg = d[f"{tag}_arg"].to_numpy().astype(int); conf = d[f"{tag}_conf"].to_numpy()
    usable = d[f"{tag}_has"].to_numpy() & (arg >= 0) & (d[f"{tag}_p1"].to_numpy() > d[f"{tag}_prej"].to_numpy()) & ~np.isnan(conf)
    calls[model] = (np.where(usable, num2idx[np.clip(arg, 0, 63)], -1), np.where(usable, conf, np.nan))
st = d.st_call.to_numpy().astype(int); q = d.st_q.to_numpy(); usable = (st != -1) & ~np.isnan(q)
calls["SeqTagger"] = (np.where(usable, np.where(st >= 0, st, mm.OFF), -1), np.where(usable, q, np.nan))
flags = {s: d[COL[s]].to_numpy().astype(bool) for s in SETS}; del d
rows = []
for model in mm.MODELS:
    called, score = calls[model]; tool = "SeqTagger" if model == "SeqTagger" else "WarpDemuX"
    for fc in mm.RUNS[model]:
        for scope in ("species", "IVT"):
            idx = np.where((fcv == fc) & (called >= 0) & (called < 4))[0]      # assigned to a loaded barcode; the scope is judged under each set's own labels below
            cb_, sb_ = called[idx], score[idx]
            for s in SETS:
                ex, scp = (exp_a, sc_a) if s == "adapter" else ((exp_3, sc_3) if s == "seg3" else (exp_p, sc_p)); eb_ = ex[idx]; inscope = scp[idx] == scope; fl = flags[s][idx]
                for b in range(4):
                    m = fl & inscope & (cb_ == b); n = int(m.sum())
                    if n == 0: continue
                    sbm = sb_[m]; cor = eb_[m] == b; q90 = float(np.quantile(sbm, 0.9)); top = sbm >= q90; k = int(cor[top].sum()); nt = int(top.sum())
                    sp = mm.SPECIES_AT[fc][b]
                    r = dict(reference_set=s, primary=(s == mm.REF_SET), model=model, fc=fc, scope=scope, panel_index=b, barcode=mm.PANEL_LABELS[tool][b], species=sp, ivt=mm.IVT_OF_SPECIES[sp],
                             assigned=n, precision_all=100 * cor.mean(), top10_cutoff=q90, top10_n=nt, top10_share_pct=100 * nt / n, top10_precision=100 * k / nt, top10_wilson_low=mm.wilson(k, nt)[0])
                    if model != "SeqTagger":
                        t1 = sbm >= 0.9995; n1 = int(t1.sum()); k1 = int(cor[t1].sum())
                        r.update(conf1_n=n1, conf1_share_pct=100 * n1 / n, conf1_precision=(100 * k1 / n1 if n1 else np.nan), conf1_wilson_low=mm.wilson(k1, n1)[0])
                    rows.append(r)
t = pd.DataFrame(rows); mm.write_table(t, "T87_label_ceiling")
v = {"primary_set": mm.REF_SET}
sp_ = t[t.scope == "species"]
for s in SETS:
    g0 = sp_[sp_.reference_set == s]; v[f"{s}_top10_min"] = float(g0.top10_precision.min()); v[f"{s}_top10_max"] = float(g0.top10_precision.max())
    for model in mm.MODELS:
        g = g0[g0.model == model]; v[f"{s}_{model}_top10_min"] = float(g.top10_precision.min()); v[f"{s}_{model}_top10_max"] = float(g.top10_precision.max())
        v[f"{s}_{model}_top10_share_min"] = float(g.top10_share_pct.min()); v[f"{s}_{model}_top10_share_max"] = float(g.top10_share_pct.max())
        if model != "SeqTagger":
            v[f"{s}_{model}_conf1_min"] = float(g.conf1_precision.min()); v[f"{s}_{model}_conf1_max"] = float(g.conf1_precision.max())
            v[f"{s}_{model}_conf1_share_min"] = float(g.conf1_share_pct.min()); v[f"{s}_{model}_conf1_share_max"] = float(g.conf1_share_pct.max())
        for fc in mm.RUNS[model]:
            h = g[g.fc == fc]; v[f"{s}_{model}_{fc}_top10_min"] = float(h.top10_precision.min()); v[f"{s}_{model}_{fc}_top10_max"] = float(h.top10_precision.max())
            if model != "SeqTagger": v[f"{s}_{model}_{fc}_conf1_min"] = float(h.conf1_precision.min()); v[f"{s}_{model}_{fc}_conf1_max"] = float(h.conf1_precision.max())
# paired differences from the 80% rule (same barcode, same run): what the alignment requirement adds to the ceiling
key = ["model", "fc", "panel_index"]; ref80 = sp_[sp_.reference_set == "aln80"].set_index(key)
for s in SETS:
    if s == "aln80": continue
    x = sp_[sp_.reference_set == s].set_index(key)
    for model in mm.MODELS:
        xm = x.loc[model]; rm = ref80.loc[model]; dd = (xm.top10_precision - rm.top10_precision)
        v[f"{s}_{model}_top10_minus_aln80_min"] = float(dd.min()); v[f"{s}_{model}_top10_minus_aln80_max"] = float(dd.max())
        if model != "SeqTagger":
            d1 = xm.conf1_precision - rm.conf1_precision; v[f"{s}_{model}_conf1_minus_aln80_min"] = float(d1.min()); v[f"{s}_{model}_conf1_minus_aln80_max"] = float(d1.max())
mm.register("ceil", v, "a18_label_ceiling.py")
pd.set_option("display.width", 250)
print(sp_.pivot_table(index=["model", "fc", "barcode"], columns="reference_set", values="top10_precision")[SETS].round(2).to_string())
w = sp_[sp_.model != "SeqTagger"]; print(w.pivot_table(index=["model", "fc", "barcode"], columns="reference_set", values="conf1_precision")[SETS].round(2).to_string())
print("share of assigned species reads at confidence 1.0 (WDX4, primary set):", w[(w.model == "WDX4") & (w.reference_set == mm.REF_SET)].conf1_share_pct.round(1).tolist())
