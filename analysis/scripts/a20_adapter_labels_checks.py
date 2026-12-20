"""Adapter-proximal labels (the alignment segment tables, written by upstream/adapter_labels.sh) checked against the cache.
Set 6 = set 2 (MAPQ >= 60 primary alignment) with the cluster table applied: reads whose 3'-most segment is another molecule are
relabelled, reads with no label (ambiguous 3'-most segment, tie, or a remainder after the last segment that is longer than TAIL_LEN
and below TAIL_A in A content, i.e. a second molecule that did not align) are removed, reads whose primary is ambiguous but whose
3'-most segment is unique are added. The cluster script's own tail rule (more than 50 non-A bases) is kept as "set6_strict" for
comparison: it removes mostly honest reads whose poly(A) tail was basecalled at about 50% A (checked against Dorado's estimate). Checks: (1) what changes and to what; (2) whether the tools' calls follow the new
labels; (3) the label ceiling under set 6 against set 2 and set 3; (4) the published-setting precision under the three sets; plus
the nature of the reads the tail rule removes. The cache rows are in sorted read-id order (01_build_cache), so read ids are
rebuilt from the master table and validated against species and MAPQ. Outputs: tables/T89_*.tsv; register prefix adp."""
import os, glob, time, numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.csv as pv, pyarrow.parquet as pq
import mm_common as mm
t0 = time.time(); v = {}
files = sorted(glob.glob(mm.SEGMENTS))
if not files: raise SystemExit("a20: no cluster tables under cluster/adapter_labels/; nothing to check")
ad = pd.concat([pd.read_csv(f, sep="\t") for f in files], ignore_index=True); print(f"adapter tables: {len(ad):,} rows from {len(files)} files")
# ---- read ids of the cache rows
t = pv.read_csv(mm.MASTER, parse_options=pv.ParseOptions(delimiter="\t"), convert_options=pv.ConvertOptions(include_columns=["read_id"], column_types={"read_id": pa.string()}))
ids = t.column("read_id").combine_chunks(); ids_sorted = ids.take(pc.sort_indices(ids)); del t, ids
cache = os.path.join(mm.CACHE, "reads.parquet"); nrows = pq.read_metadata(cache).num_rows; assert len(ids_sorted) == nrows, (len(ids_sorted), nrows)
mask = pc.is_in(ids_sorted, value_set=pa.array(ad.read_id.unique())); pos = np.flatnonzero(mask.to_numpy(zero_copy_only=False))
rowmap = pd.DataFrame({"read_id": ids_sorted.take(pa.array(pos)).to_pandas().to_numpy(), "row": pos}); del ids_sorted
ad = ad.merge(rowmap, on="read_id", how="left"); print(f"matched to cache rows: {ad.row.notna().sum():,} of {len(ad):,}  ({time.time()-t0:.0f}s)")
ad = ad[ad.row.notna()].copy(); ad["row"] = ad.row.astype(int)
cols = ["fc", "scope", "origin", "exp", "mapq", "rlen", "alen", "ref_mapq60", "ref_aln80", "ref_adapter", "exp_adapter", "ref_seg3", "exp_seg3", "st_call", "st_q", "w4_def", "w10_def", "w4_has", "w4_arg", "w4_conf", "w4_p1", "w4_prej", "w10_has", "w10_arg", "w10_conf", "w10_p1", "w10_prej"]
d = pq.read_table(cache, columns=cols).to_pandas(); print(f"cache loaded ({time.time()-t0:.0f}s)")       # primary labels, read directly (not through mm.load) so that this check is the same in every build
# ---- validate the mapping: species/IVT and MAPQ of the primary must agree
orig = d.origin.astype(str).to_numpy()[ad.row.to_numpy()]; mq = d.mapq.to_numpy()[ad.row.to_numpy()]; fcc = d.fc.astype(str).to_numpy()[ad.row.to_numpy()]
ok = (orig == ad.primary_label.to_numpy()) & (mq == ad.primary_mapq.to_numpy()) & (fcc == ad.fc.to_numpy())
print(f"mapping check: origin, MAPQ and flow cell agree for {ok.sum():,} of {len(ad):,} matched reads ({100*ok.mean():.4f}%)"); v["mapping_agree_pct"] = float(100 * ok.mean()); v["matched_reads"] = int(len(ad))
ad = ad[ok].copy()
TAIL_LEN, TAIL_A = 300, 0.7
ad["A_frac"] = 1 - ad.tail_nonA / ad.tail_len.clip(lower=1); ad["label_strict"] = ad.label; ad["reason_strict"] = ad.reason
foreign = (ad.tail_len > TAIL_LEN) & (ad.A_frac < TAIL_A)
ad["reason"] = np.where(ad.reason_strict == "tie", "tie", np.where(ad.adapter_mapq < 60, "mapq", np.where(foreign, "tail", "ok")))
ad["label"] = np.where(ad.reason == "ok", ad.adapter_label, "none")
ad["label7"] = np.where(np.isin(ad.reason, ["ok", "tail"]), ad.adapter_label, "none")          # set 7: the remainder rule not applied
ad["changed"] = (ad.label != np.where(ad.primary_mapq >= 60, ad.primary_label, "none")).astype(int)
v["tail_rule_min_len"] = TAIL_LEN; v["tail_rule_max_A"] = TAIL_A
# ---- build set 6 on the cache
fcv = d.fc.astype(str).to_numpy(); sc = d.scope.astype(str).to_numpy(); exp = d.exp.to_numpy().astype(int)
in2 = d.ref_mapq60.to_numpy().astype(bool); in3 = d.ref_aln80.to_numpy().astype(bool)
def panel(fc, lab):
    sp = mm.SPECIES_OF_IVT.get(lab, lab); return mm.DESIGN[fc][sp]
def build(labcol):
    i6 = in2.copy(); e6 = exp.copy(); s6 = sc.copy(); set2lab = np.where(ad.primary_mapq >= 60, ad.primary_label, "none")
    for r, lab, f in zip(ad.row.to_numpy(), ad[labcol].to_numpy(), ad.fc.to_numpy()):
        if lab == "none": i6[r] = False
        else: i6[r] = True; e6[r] = panel(f, lab); s6[r] = "IVT" if lab in mm.IVTS else "species"
    return i6, e6, s6
in6, exp6, sc6 = build("label"); in6s, exp6s, sc6s = build("label_strict"); in7, exp7, sc7 = build("label7")
for nm, (i6, e6) in (("set 6", (in6, exp6)), ("set 6 strict", (in6s, exp6s)), ("set 7", (in7, exp7))):
    print(f"set 2: {in2.sum():,} reads | {nm}: {i6.sum():,} reads | removed {int((in2 & ~i6).sum()):,} | added {int((~in2 & i6).sum()):,} | relabelled {int((in2 & i6 & (e6 != exp)).sum()):,}  ({time.time()-t0:.0f}s)")
    v[f"{nm.replace(' ', '_')}_reads"] = int(i6.sum()); v[f"{nm.replace(' ', '_')}_removed"] = int((in2 & ~i6).sum()); v[f"{nm.replace(' ', '_')}_added"] = int((~in2 & i6).sum()); v[f"{nm.replace(' ', '_')}_relabelled"] = int((in2 & i6 & (e6 != exp)).sum())
v["set_2_reads"] = int(in2.sum())
same = (in6 == d.ref_adapter.to_numpy()).all() and (exp6[in6] == d.exp_adapter.to_numpy()[in6]).all(); print("set 6 rebuilt here equals the cache columns ref_adapter / exp_adapter:", bool(same)); v["cache_set6_consistent"] = int(bool(same))
assert same, "the cache's set 6 differs from the one rebuilt from the cluster tables"
same7 = (in7 == d.ref_seg3.to_numpy()).all() and (exp7[in7] == d.exp_seg3.to_numpy()[in7]).all(); print("set 7 rebuilt here equals the cache columns ref_seg3 / exp_seg3:", bool(same7)); v["cache_set7_consistent"] = int(bool(same7))
assert same7, "the cache's set 7 differs from the one rebuilt from the cluster tables"
v["set_7_admitted_vs_set_6"] = int((in7 & ~in6).sum()); v["set_7_admitted_relabelled_vs_primary"] = int((in7 & ~in6 & (exp7 != exp)).sum()); v["set_6_not_in_set_7"] = int((in6 & ~in7).sum())
# ---- (1) what changes: categories among set-2 members, and the relabelling cross-tab
m2 = ad[ad.primary_mapq >= 60]; cat = np.where(m2.label == "none", "removed: " + m2.reason, np.where(m2.label != m2.primary_label, "relabelled", "unchanged"))
c1 = pd.crosstab(m2.fc, cat); c1["set2_reads"] = [int((in2 & (fcv == f)).sum()) for f in c1.index]
for k in [c for c in c1.columns if c != "set2_reads"]: c1[k + "_pct"] = 100 * c1[k] / c1.set2_reads
cs = pd.crosstab(m2.fc, np.where(m2.label_strict == "none", "removed: " + m2.reason_strict, np.where(m2.label_strict != m2.primary_label, "relabelled", "unchanged")))
c1["strict_removed_tail"] = cs.get("removed: tail", 0); c1["strict_removed_tail_pct"] = 100 * c1.strict_removed_tail / c1.set2_reads
mm.write_table(c1.reset_index(), "T89_adapter_changes_by_flowcell"); print(c1.round(3).to_string())
rl = m2[(m2.label != "none") & (m2.label != m2.primary_label)]
xt = pd.crosstab([rl.fc, rl.primary_label], rl.label); mm.write_table(xt.reset_index(), "T89_adapter_relabelling_crosstab"); print(xt.to_string())
added = ad[(ad.primary_mapq < 60) & (ad.label != "none")]; v["added_reads"] = int(len(added))
for f in mm.FCS:
    g = m2[m2.fc == f]; n2 = (in2 & (fcv == f)).sum()
    v[f"relabelled_pct_{f}"] = float(100 * ((g.label != "none") & (g.label != g.primary_label)).sum() / n2); v[f"removed_tail_pct_{f}"] = float(100 * ((g.label == "none") & (g.reason == "tail")).sum() / n2)
    v[f"removed_mapq_pct_{f}"] = float(100 * ((g.label == "none") & (g.reason == "mapq")).sum() / n2); v[f"two_segment_pct_{f}"] = float(100 * (g.n_segments > 1).sum() / n2)
# ---- (2) do the tools' calls follow the new labels?  default calls; SeqTagger at baseQ >= 50
calls = {"WDX4": d.w4_def.to_numpy().astype(int), "WDX10": d.w10_def.to_numpy().astype(int), "SeqTagger": np.where((d.st_call.to_numpy() >= 0) & (d.st_q.to_numpy() >= 50), d.st_call.to_numpy(), -1).astype(int)}
rows = []
for model in mm.MODELS:
    c = calls[model]
    for f in mm.RUNS[model]:
        g = rl[rl.fc == f]; rr = g.row.to_numpy(); cc = c[rr]; has = cc >= 0
        old = np.array([panel(f, l) for l in g.primary_label]); new = np.array([panel(f, l) for l in g.label])
        base = in2 & (fcv == f) & (sc == "species") & (c >= 0); base_agree = 100 * (c[base] == exp[base]).mean()
        tl = m2[(m2.fc == f) & (m2.label == "none") & (m2.reason == "tail")]; rt = tl.row.to_numpy(); ct = c[rt]; ht = ct >= 0; oldt = np.array([panel(f, l) for l in tl.primary_label])
        rows.append(dict(model=model, fc=f, relabelled_reads=int(len(g)), with_call=int(has.sum()), agree_old_label_pct=100 * (cc[has] == old[has]).mean(), agree_new_label_pct=100 * (cc[has] == new[has]).mean(),
                         tail_removed_reads=int(len(tl)), tail_with_call=int(ht.sum()), tail_agree_primary_pct=100 * (ct[ht] == oldt[ht]).mean(), all_set2_agree_pct=base_agree))
c2 = pd.DataFrame(rows); mm.write_table(c2, "T89_adapter_calls_follow_labels"); pd.set_option("display.width", 250); print(c2.round(2).to_string(index=False))
for r in c2.itertuples():
    v[f"follow_{r.model}_{r.fc}_old"] = float(r.agree_old_label_pct); v[f"follow_{r.model}_{r.fc}_new"] = float(r.agree_new_label_pct); v[f"tail_{r.model}_{r.fc}_agree"] = float(r.tail_agree_primary_pct); v[f"tail_{r.model}_{r.fc}_all"] = float(r.all_set2_agree_pct)
v["follow_new_min"] = float(c2.agree_new_label_pct.min()); v["follow_old_max"] = float(c2.agree_old_label_pct.max()); v["tail_agree_min"] = float(c2.tail_agree_primary_pct.min()); v["tail_agree_max"] = float(c2.tail_agree_primary_pct.max())
# ---- nature of the tail-removed reads
for nm, lab_, rs_ in (("set 6", "label", "reason"), ("set 6 strict", "label_strict", "reason_strict")):
    tl = m2[(m2[lab_] == "none") & (m2[rs_] == "tail")]; rt = tl.row.to_numpy(); frac = (d.alen.to_numpy()[rt] / np.maximum(d.rlen.to_numpy()[rt], 1)); tl = tl.assign(aligned_frac=frac, in_set3=in3[rt])
    print("%s, tail-removed reads (set-2 members): n %d, tail length median %.0f, A fraction median %.2f; aligned fraction median %.2f; in set 3 (80%% rule): %.1f%%" % (nm, len(tl), tl.tail_len.median(), tl.A_frac.median(), tl.aligned_frac.median(), 100 * tl.in_set3.mean()))
    k = nm.replace(" ", "_"); v[f"{k}_tail_removed"] = int(len(tl)); v[f"{k}_tail_removed_in_set3_pct"] = float(100 * tl.in_set3.mean()); v[f"{k}_tail_removed_A_frac_median"] = float(tl.A_frac.median()); v[f"{k}_tail_removed_len_median"] = float(tl.tail_len.median())
# ---- (3) label ceiling (top tenth) and (4) published-setting precision, sets 2, 3, 6
num2idx = np.full(64, mm.OFF); num2idx[mm.WDX_BC] = np.arange(4); score = {}
for model, tag in mm.TAG.items():
    arg = d[f"{tag}_arg"].to_numpy().astype(int); conf = d[f"{tag}_conf"].to_numpy(); usable = d[f"{tag}_has"].to_numpy() & (arg >= 0) & (d[f"{tag}_p1"].to_numpy() > d[f"{tag}_prej"].to_numpy()) & ~np.isnan(conf)
    score[model] = (np.where(usable, num2idx[np.clip(arg, 0, 63)], -1), np.where(usable, conf, np.nan))
st = d.st_call.to_numpy().astype(int); q = d.st_q.to_numpy(); us = (st != -1) & ~np.isnan(q); score["SeqTagger"] = (np.where(us, np.where(st >= 0, st, mm.OFF), -1), np.where(us, q, np.nan))
# the internal-adapter effect: agreement with the upstream (old) and adapter-side (new) label by distance of the junction from the 3' end
m2 = m2.assign(junction_from_3p=m2.read_len - m2.adapter_qstart + 1); rl = m2[(m2.label != "none") & (m2.label != m2.primary_label)]; rows = []
for model in mm.MODELS:
    c = calls[model]
    for f in mm.RUNS[model]:
        g = rl[rl.fc == f]; cc = c[g.row.to_numpy()]; has = cc >= 0; old_ = np.array([panel(f, l) for l in g.primary_label]); new_ = np.array([panel(f, l) for l in g.label]); bb = pd.cut(g.junction_from_3p, [0, 200, 400, 700, 1000, 2000, 10**6])
        for b_ in bb.cat.categories:
            m = (bb == b_).to_numpy() & has
            if m.sum() >= 30: rows.append(dict(model=model, fc=f, junction_from_3p=str(b_), reads=int(m.sum()), agree_upstream_pct=100 * (cc[m] == old_[m]).mean(), agree_adapter_side_pct=100 * (cc[m] == new_[m]).mean()))
c5 = pd.DataFrame(rows); mm.write_table(c5, "T89_internal_adapter_by_junction_distance"); print(c5.round(1).to_string(index=False))
for model in mm.MODELS:
    g = c5[c5.model == model]; near = g[g.junction_from_3p == "(0, 200]"]; far = g[g.junction_from_3p == "(1000, 2000]"]
    v[f"internal_{model}_near_upstream_min"] = float(near.agree_upstream_pct.min()); v[f"internal_{model}_near_upstream_max"] = float(near.agree_upstream_pct.max()); v[f"internal_{model}_far_upstream_max"] = float(far.agree_upstream_pct.max())
SETS = {"set2": (in2, exp, sc), "set3": (in3, exp, sc), "set6": (in6, exp6, sc6), "set6_strict": (in6s, exp6s, sc6s), "set7": (in7, exp7, sc7)}
rows, prow = [], []
for sname, (flag, ex, scp) in SETS.items():
    for model in mm.MODELS:
        called, s_ = score[model]; c = calls[model]
        for f in mm.RUNS[model]:
            base = flag & (fcv == f) & (scp == "species")
            for b in range(4):
                m = base & (called == b); sb = s_[m]; cor = ex[m] == b; q90 = np.quantile(sb, 0.9); top = sb >= q90
                rows.append(dict(reference_set=sname, model=model, fc=f, panel_index=b, assigned=int(m.sum()), top10_precision=100 * cor[top].mean(), top10_n=int(top.sum())))
            inp = base & (c >= 0); prow.append(dict(reference_set=sname, model=model, fc=f, reference_reads=int(base.sum()), in_panel_pct=100 * inp.sum() / base.sum(), precision=100 * (c[inp] == ex[inp]).mean()))
c3 = pd.DataFrame(rows); mm.write_table(c3, "T89_adapter_label_ceiling"); c4 = pd.DataFrame(prow); mm.write_table(c4, "T89_adapter_published_settings")
print(c3.pivot_table(index=["model", "fc", "panel_index"], columns="reference_set", values="top10_precision").round(2).to_string())
print(c4.pivot_table(index=["model", "fc"], columns="reference_set", values=["precision", "in_panel_pct", "reference_reads"]).round(3).to_string())
for sname in SETS:
    for model in mm.MODELS:
        g = c3[(c3.reference_set == sname) & (c3.model == model)]; v[f"ceiling_{sname}_{model}_min"] = float(g.top10_precision.min()); v[f"ceiling_{sname}_{model}_max"] = float(g.top10_precision.max())
        for f in mm.RUNS[model]:
            h = c4[(c4.reference_set == sname) & (c4.model == model) & (c4.fc == f)].iloc[0]; v[f"published_{sname}_{model}_{f}_precision"] = float(h.precision); v[f"published_{sname}_{model}_{f}_in_panel"] = float(h.in_panel_pct); v[f"reference_reads_{sname}_{f}"] = int(h.reference_reads)
mm.register("adp", v, "a20_adapter_labels_checks.py"); print(f"done ({time.time()-t0:.0f}s)")
