"""Build the per-read cache: one compact row for every basecalled read, with truth, read properties,
each tool's default call, WarpDemuX raw predictions (both models) and the SeqTagger barcode index.

Inputs (read only):  master_table.tsv.gz, wdx_raw_predictions.tsv.gz, data/flowcell{2,3}_seqtagger_b96/pod5.demux.tsv.gz
Output:              cache/reads.parquet, tables/T00_cache_checks.txt
"""
import os
import sys
import time
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.csv as pv
import pyarrow.compute as pc
import pyarrow.parquet as pq
import mm_common as mm

t0 = time.time()
os.makedirs(mm.CACHE, exist_ok=True); os.makedirs(mm.TAB, exist_ok=True)
LOG = open(os.path.join(mm.TAB, "T00_cache_checks.txt"), "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); LOG.write(s + "\n"); LOG.flush()


# ------------------------------------------------------------------ master table
cols = ["read_id", "flow_cell", "target_type", "species", "ivt_identity", "expected_barcode",
        "detected_barcode_seqtagger", "seqtagger_confidence", "detected_barcode_wdx4", "wdx4_confidence",
        "detected_barcode_wdx10", "wdx10_confidence", "MAPQ", "mean_read_qscore", "read_length",
        "aligned_query_length", "polyA_length", "polyA_estimation_status"]
types = {"read_id": pa.string(), "seqtagger_confidence": pa.float32(), "wdx4_confidence": pa.float32(),
         "wdx10_confidence": pa.float32(), "MAPQ": pa.int16(), "mean_read_qscore": pa.float32(),
         "read_length": pa.int32(), "aligned_query_length": pa.int32(), "polyA_length": pa.float32()}
for c in cols:
    if c not in types:
        types[c] = pa.dictionary(pa.int32(), pa.string())
m = pv.read_csv(mm.MASTER, read_options=pv.ReadOptions(block_size=128 << 20),
                parse_options=pv.ParseOptions(delimiter="\t"),
                convert_options=pv.ConvertOptions(include_columns=cols, column_types=types, null_values=[""],
                                                  strings_can_be_null=True))
m = m.combine_chunks()
say(f"master rows: {m.num_rows:,}  ({time.time()-t0:.0f}s)")

# ------------------------------------------------------------------ WarpDemuX raw predictions
s = pv.read_csv(mm.SIDE, read_options=pv.ReadOptions(block_size=128 << 20), parse_options=pv.ParseOptions(delimiter="\t"),
                convert_options=pv.ConvertOptions(column_types={
                    "read_id": pa.string(), "flowcell": pa.dictionary(pa.int32(), pa.string()),
                    "model": pa.dictionary(pa.int32(), pa.string()), "shipped_call": pa.dictionary(pa.int32(), pa.string()),
                    "bc_argmax": pa.dictionary(pa.int32(), pa.string()), "confidence_score": pa.float32(),
                    "bc_p1": pa.float32(), "bc_margin": pa.float32(), "p_reject": pa.float32()},
                    null_values=[""], strings_can_be_null=True))
say(f"raw prediction rows: {s.num_rows:,}  ({time.time()-t0:.0f}s)")


def bcnum(arr):
    """'WDX_bc07' -> 7, 'WDX_reject' / null -> -1  (returns int8 numpy)."""
    p = arr.to_pandas().astype("string")
    out = pd.to_numeric(p.str.extract(r"bc(\d+)")[0], errors="coerce").fillna(-1).astype("int8").to_numpy()
    return out


for model, tag in (("WDX4", "w4"), ("WDX10", "w10")):
    sub = s.filter(pc.equal(pc.cast(s["model"], pa.string()), model)).combine_chunks()
    n_dup = sub.num_rows - len(pc.unique(sub["read_id"]))
    say(f"{model}: raw rows {sub.num_rows:,}; duplicate read ids {n_dup}")
    t = pa.table({"read_id": sub["read_id"],
                  f"{tag}_arg": pa.array(bcnum(sub["bc_argmax"])), f"{tag}_ship": pa.array(bcnum(sub["shipped_call"])),
                  f"{tag}_conf": sub["confidence_score"], f"{tag}_p1": sub["bc_p1"], f"{tag}_prej": sub["p_reject"],
                  f"{tag}_margin": sub["bc_margin"], f"{tag}_has": pa.array(np.ones(sub.num_rows, dtype=bool))})
    m = m.join(t, keys="read_id", join_type="left outer").combine_chunks()
    say(f"  joined; master rows now {m.num_rows:,}; matched {pc.sum(pc.fill_null(m[tag + '_has'], False)).as_py():,}  ({time.time()-t0:.0f}s)")
del s

# ------------------------------------------------------------------ SeqTagger barcode index
parts = []
for fc, path in mm.SEQT_RAW.items():
    x = pv.read_csv(path, parse_options=pv.ParseOptions(delimiter="\t"),
                    convert_options=pv.ConvertOptions(include_columns=["read_id", "barcode", "mapQ", "baseQ"],
                                                      column_types={"read_id": pa.string(), "barcode": pa.float32(), "mapQ": pa.float32(), "baseQ": pa.float32()}))
    say(f"SeqTagger per-read file {fc}: {x.num_rows:,} rows")
    parts.append(x)
x = pa.concat_tables(parts).combine_chunks()
say(f"SeqTagger per-read: duplicate read ids {x.num_rows - len(pc.unique(x['read_id']))}")
x = pa.table({"read_id": x["read_id"], "st_idx": pc.cast(x["barcode"], pa.int16()), "st_q_raw": x["baseQ"], "st_mapq": x["mapQ"]})
m = m.join(x, keys="read_id", join_type="left outer").combine_chunks()
say(f"  joined; master rows now {m.num_rows:,}; matched {m.num_rows - m['st_idx'].null_count:,}  ({time.time()-t0:.0f}s)")
del x, parts

# ------------------------------------------------------------------ compact pandas frame
# ------------------------------------------------------------------ adapter-proximal labels (set 6), from the alignment segment tables (upstream/adapter_labels.sh)
# One line per read whose label could differ from the MAPQ >= 60 primary label. Rule: the 3'-most aligned segment labels
# the read if its own MAPQ is 60 and the remainder after it is not a second molecule (longer than TAIL_LEN with under TAIL_A A); ties and
# ambiguous 3'-most segments give no label. Reads absent from the tables keep the primary label and set-2 membership.
import glob
TAIL_LEN, TAIL_A = 300, 0.7
afiles = sorted(glob.glob(mm.SEGMENTS))
if afiles:
    at = pa.concat_tables([pv.read_csv(f, parse_options=pv.ParseOptions(delimiter="\t"), convert_options=pv.ConvertOptions(include_columns=["read_id", "n_segments", "adapter_label", "adapter_mapq", "tail_len", "tail_nonA", "reason"],
                                      column_types={"read_id": pa.string(), "n_segments": pa.int16(), "adapter_label": pa.string(), "adapter_mapq": pa.int16(), "tail_len": pa.int32(), "tail_nonA": pa.int32(), "reason": pa.string()})) for f in afiles]).combine_chunks()
    ap = at.to_pandas(); afrac = 1 - ap.tail_nonA / ap.tail_len.clip(lower=1)
    reason = np.where(ap.reason == "tie", "tie", np.where(ap.adapter_mapq < 60, "mapq", np.where((ap.tail_len > TAIL_LEN) & (afrac < TAIL_A), "tail", "ok")))
    ap = pd.DataFrame({"read_id": ap.read_id, "ad_label": np.where(reason == "ok", ap.adapter_label, "none"), "ad_label3": np.where(np.isin(reason, ["ok", "tail"]), ap.adapter_label, "none"), "ad_reason": reason, "ad_segments": ap.n_segments.astype("int16")})     # ad_label3: set 7, the remainder rule not applied
    assert ap.read_id.is_unique
    apt = pa.table({"read_id": pa.array(ap.read_id.to_numpy(), type=pa.string()), "ad_label": pa.array(ap.ad_label, type=pa.string()), "ad_label3": pa.array(ap.ad_label3, type=pa.string()), "ad_reason": pa.array(ap.ad_reason, type=pa.string()), "ad_segments": pa.array(ap.ad_segments.to_numpy(), type=pa.int16())})
    m = m.join(apt, keys="read_id", join_type="left outer").combine_chunks()
    say(f"  adapter labels: {len(ap):,} table rows from {len(afiles)} files; matched {m.num_rows - m['ad_label'].null_count:,}  ({time.time()-t0:.0f}s)")
else:
    say("  adapter labels: no cluster tables found under cluster/adapter_labels/; set 6 falls back to set 2")
    m = m.append_column("ad_label", pa.nulls(m.num_rows, pa.string())).append_column("ad_label3", pa.nulls(m.num_rows, pa.string())).append_column("ad_reason", pa.nulls(m.num_rows, pa.string())).append_column("ad_segments", pa.nulls(m.num_rows, pa.int16()))
m = m.sort_by("read_id").combine_chunks()     # the hash joins above do not preserve row order; sort so that every rebuild gives the same rows in the same order (combine_chunks keeps the pandas conversion fast)
say(f"  sorted by read_id  ({time.time()-t0:.0f}s)")
m = m.drop_columns(["read_id"])
df = m.to_pandas(); del m
out = pd.DataFrame(index=df.index)
out["fc"] = df.flow_cell.astype(str).astype("category")
out["scope"] = df.target_type.astype(str).astype("category")
ivt = df.ivt_identity.astype("string").str.replace("IVT_", "", regex=False).str.replace("_luciferase", "", regex=False)
origin = df.species.astype("string").fillna(ivt).fillna("")
out["origin"] = origin.astype("category")
wdx_map = {f"WDX_bc{b:02d}": i for i, b in enumerate(mm.WDX_BC)}
st_map = {f"BC-{i+1:02d}": i for i in range(4)}
eb = df.expected_barcode.astype("string")
out["exp"] = eb.map({**wdx_map, **st_map}).fillna(-1).astype("int8")
out["mapq"] = df.MAPQ.fillna(0).astype("int16")
out["qs"] = df.mean_read_qscore.astype("float32")
out["rlen"] = df.read_length.fillna(0).astype("int32")
out["alen"] = df.aligned_query_length.fillna(0).astype("int32")
out["pa_len"] = df.polyA_length.astype("float32")
out["pa_status"] = df.polyA_estimation_status.astype(str).astype("category")
frac = np.where(out.rlen > 0, out.alen / np.maximum(out.rlen, 1), 0.0)
out["ref"] = out.scope.isin(["species", "IVT"]).to_numpy() & (out.mapq.to_numpy() >= 60) & (frac >= 0.8)
mapped = out.scope.isin(["species", "IVT"]).to_numpy(); mq60 = mapped & (out.mapq.to_numpy() >= 60)      # one flag per reference set (mm.REF_COLS)
out["ref_mapq60"] = mq60; out["ref_aln80"] = mq60 & (frac >= 0.8); out["ref_aln90"] = mq60 & (frac >= 0.9); out["ref_aln95"] = mq60 & (frac >= 0.95); out["ref_nofilter"] = mapped
# set 6 columns: membership, and the origin / panel index / scope under the adapter-proximal label (primary values where the label is unchanged)
adl = df.ad_label.astype("string"); present = adl.notna().to_numpy(); labelled = (present & (adl != "none").fillna(False)).to_numpy()
out["ref_adapter"] = np.where(present, labelled, mq60)
oa = np.where(labelled, adl.fillna("").to_numpy(), origin.to_numpy()); out["origin_adapter"] = pd.Categorical(oa)
sp_of = {**{s: s for s in mm.SPECIES}, **mm.SPECIES_OF_IVT}
key = pd.Series(out.fc.astype(str).to_numpy()) + "|" + pd.Series(oa)
pmap = {f"{fc}|{o}": mm.DESIGN[fc][sp_of[o]] for fc in mm.FCS for o in list(mm.SPECIES) + list(mm.IVTS)}
out["exp_adapter"] = key.map(pmap).fillna(pd.Series(out.exp.to_numpy())).astype("int8").to_numpy()
out["scope_adapter"] = pd.Categorical(np.where(np.isin(oa, mm.IVTS), "IVT", np.where(np.isin(oa, mm.SPECIES), "species", out.scope.astype(str).to_numpy())))
out["adapter_reason"] = pd.Categorical(np.where(present, df.ad_reason.astype("string").fillna("absent").to_numpy(), "absent"))
out["adapter_segments"] = df.ad_segments.fillna(1).astype("int16").to_numpy()
out["ref_unsplit"] = mq60 & (out["adapter_segments"].to_numpy() == 1)          # exploratory set "unsplit": uniquely placed primary alignment and no supplementary alignment; labels are the primary's
# set 7 columns, the 3'-segment confident mapping set: the 3'-most aligned segment labels the read whenever it is uniquely
# placed (MAPQ 60, no tie); the remainder rule of set 6 is not applied, so the reads it excluded enter with their 3'-most label
adl3 = df.ad_label3.astype("string"); labelled3 = (present & (adl3 != "none").fillna(False)).to_numpy()
out["ref_seg3"] = np.where(present, labelled3, mq60)
oa3 = np.where(labelled3, adl3.fillna("").to_numpy(), origin.to_numpy()); out["origin_seg3"] = pd.Categorical(oa3)
key3 = pd.Series(out.fc.astype(str).to_numpy()) + "|" + pd.Series(oa3)
out["exp_seg3"] = key3.map(pmap).fillna(pd.Series(out.exp.to_numpy())).astype("int8").to_numpy()
out["scope_seg3"] = pd.Categorical(np.where(np.isin(oa3, mm.IVTS), "IVT", np.where(np.isin(oa3, mm.SPECIES), "species", out.scope.astype(str).to_numpy())))


def master_call(col, mapping):
    c = df[col].astype("string")
    v = c.map(mapping)                         # in-panel -> 0..3
    off = (c == "off_panel").fillna(False).to_numpy(dtype=bool)
    v = v.astype("float64").to_numpy(copy=True)
    v[off] = -2                                # off-panel -> -2
    v[np.isnan(v)] = -1                        # unassigned / absent from the tool's output -> -1
    return pd.Series(v.astype("int8"), index=c.index)


out["st_call"] = master_call("detected_barcode_seqtagger", st_map)
out["st_q"] = df.seqtagger_confidence.astype("float32")
out["st_idx"] = df.st_idx.fillna(-1).astype("int16")
out["st_q_raw"] = df.st_q_raw.astype("float32")
out["st_mapq"] = df.st_mapq.astype("float32")
out["w4_def"] = master_call("detected_barcode_wdx4", wdx_map)
out["w4_defconf"] = df.wdx4_confidence.astype("float32")
out["w10_def"] = master_call("detected_barcode_wdx10", wdx_map)
out["w10_defconf"] = df.wdx10_confidence.astype("float32")
for tag in ("w4", "w10"):
    out[f"{tag}_has"] = df[f"{tag}_has"].fillna(False).astype(bool)
    out[f"{tag}_arg"] = df[f"{tag}_arg"].fillna(-1).astype("int8")      # barcode NUMBER of the best barcode (3..12), -1 none
    out[f"{tag}_ship"] = df[f"{tag}_ship"].fillna(-1).astype("int8")    # barcode NUMBER of the default call, -1 reject/none
    for k in ("conf", "p1", "prej", "margin"):
        out[f"{tag}_{k}"] = df[f"{tag}_{k}"].astype("float32")
del df
pq.write_table(pa.Table.from_pandas(out, preserve_index=False), os.path.join(mm.CACHE, "reads.parquet"), compression="zstd")
say(f"wrote cache/reads.parquet: {len(out):,} rows, {out.shape[1]} columns  ({time.time()-t0:.0f}s)")

# ------------------------------------------------------------------ checks against published counts
say("\n=== CHECKS ===")
say("reads per flow cell (expected 1,813,929 / 5,166,099 / 5,170,214 / 5,597,114; total 17,747,356):")
say(out.groupby("fc", observed=True).size().to_string(), "| total", f"{len(out):,}")
r = out[out.ref]
say("\nreference set (draft of the 28th: 12,317,897 species; 307,023 IVT):")
say(r.groupby("scope", observed=True).size().to_string())
mq = out[out.scope.isin(["species", "IVT"]) & (out.mapq >= 60)]
rem = (mq.groupby(["scope", "fc"], observed=True).size() - r.groupby(["scope", "fc"], observed=True).size())
say("\nremoved by the 80% rule (draft of the 28th, Supp Fig 1D: IVT 1,509/4,407/2,577/3,646; species 43,715/137,510/146,776/133,783):")
say(rem.to_string())
a6 = out.ref_adapter.to_numpy(); s2 = out.ref_mapq60.to_numpy(); relab = a6 & s2 & (out.exp_adapter.to_numpy() != out.exp.to_numpy())
say(f"\nset 6 (adapter-proximal): {int(a6.sum()):,} reads | set 2: {int(s2.sum()):,} | removed {int((s2 & ~a6).sum()):,} | added {int((~s2 & a6).sum()):,} | relabelled {int(relab.sum()):,}")
say(out[out.ref_adapter].groupby("scope_adapter", observed=True).size().to_string())
a7 = out.ref_seg3.to_numpy(); relab7 = a7 & s2 & (out.exp_seg3.to_numpy() != out.exp.to_numpy()); adm = a7 & ~a6
say(f"\nset 7 (3'-segment confident mapping): {int(a7.sum()):,} reads | removed vs set 2 {int((s2 & ~a7).sum()):,} | added {int((~s2 & a7).sum()):,} | relabelled {int(relab7.sum()):,} | admitted relative to set 6 {int(adm.sum()):,}, of which labelled differently from the primary alignment {int((adm & (out.exp_seg3.to_numpy() != out.exp.to_numpy())).sum()):,} | set 6 members not in set 7: {int((a6 & ~a7).sum()):,}")
say(out[out.ref_seg3].groupby("scope_seg3", observed=True).size().to_string())
say("\ndesign check: reference reads by flow cell, origin and expected panel index")
say(r.groupby(["fc", "origin", "exp"], observed=True).size().to_string())
say("\nSeqTagger: barcode index versus master call (FC2, FC3; all reads)")
st = out[out.fc.isin(["FC2", "FC3"])]
inpanel_idx = st.st_idx.isin(mm.ST_BC)
say("  reads with a per-read index:", f"{(st.st_idx >= 0).sum():,}", "| with a master call:", f"{(st.st_call != -1).sum():,}")
say("  index in panel & master in panel:", f"{(inpanel_idx & (st.st_call >= 0)).sum():,}",
    "| index in panel, master not:", f"{(inpanel_idx & (st.st_call < 0)).sum():,}",
    "| master in panel, index not:", f"{(~inpanel_idx & (st.st_call >= 0)).sum():,}")
both = st[(st.st_idx >= 0) & st.st_q.notna()]
say("  max |baseQ(master) - baseQ(per-read file)|:", float(np.nanmax(np.abs(both.st_q - both.st_q_raw))))
idx_map = {b: i for i, b in enumerate(mm.ST_BC)}
agree = (both.st_idx.map(idx_map).fillna(-2).astype(int) == both.st_call).mean()
say("  agreement of mapped index with master call:", f"{100*agree:.4f}%")
say("\nWarpDemuX: default call in master versus default call in raw table (FC1, FC4)")
wd = out[out.fc.isin(["FC1", "FC4"])]
num2idx = {b: i for i, b in enumerate(mm.WDX_BC)}
for tag in ("w4", "w10"):
    ship_idx = wd[f"{tag}_ship"].map(lambda b: num2idx.get(b, -2 if b >= 0 else -1)).astype(int)
    a = (ship_idx == wd[f"{tag}_def"]).mean()
    say(f"  {tag}: reads with raw prediction {wd[tag+'_has'].sum():,} of {len(wd):,}; default-call agreement {100*a:.4f}%;",
        f"max |conf diff| where both present {float(np.nanmax(np.abs(wd[tag+'_conf'] - wd[tag+'_defconf']))):.4g}")
say(f"\ndone in {time.time()-t0:.0f}s")
