"""Count cubes for every threshold analysis.

For each model and flow cell, reference reads are counted by (scope, true panel index, called, score bin):
  called 0..3 = loaded barcode, 4 = off-panel barcode.  Reads with no usable prediction are not in the cube;
  they are in the totals N[(fc, scope, true)], which are the denominators for retention.
WarpDemuX: the call is the highest-scoring barcode and the score is the framework's confidence (top class minus
  second class), for reads where a barcode, not the reject class, is the top class.  Both models, raw predictions.
SeqTagger: the call is the decoded barcode and the score is its baseQ.
A second set of cubes counts ALL reads (truth ignored) for the yield analysis.
Also verifies that applying the original thresholds to the raw predictions reproduces each tool's default calls.
"""
import os, pickle, time
import numpy as np, pandas as pd
import mm_common as mm
t0 = time.time()
cols = ["fc", "scope", "origin", "exp", "ref", "st_call", "st_q", "st_idx",
        "w4_def", "w10_def", "w4_has", "w10_has", "w4_arg", "w10_arg", "w4_ship", "w10_ship",
        "w4_conf", "w10_conf", "w4_p1", "w10_p1", "w4_prej", "w10_prej"]
d = mm.load(cols)
print(f"loaded {len(d):,} reads ({time.time()-t0:.0f}s)")
num2idx = np.full(64, mm.OFF, dtype=np.int8); num2idx[mm.WDX_BC] = np.arange(4)
LOG = open(os.path.join(mm.TAB, "T00_default_reproduction.txt"), "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n")

H, HALL, N, NALL = {}, {}, {}, {}
scope_code = d.scope.map({"species": 0, "IVT": 1}).astype("float").fillna(-1).astype(int).to_numpy()
fc_arr = d.fc.astype(str).to_numpy(); ref = d.ref.to_numpy(); exp = d.exp.to_numpy().astype(int)
for fc in mm.FCS:
    mfc = fc_arr == fc
    NALL[fc] = int(mfc.sum())
    for sc, name in ((0, "species"), (1, "IVT")):
        m = mfc & ref & (scope_code == sc)
        N[(fc, name)] = np.bincount(exp[m], minlength=4).astype(np.int64)

for model, tag in mm.TAG.items():
    arg = d[f"{tag}_arg"].to_numpy().astype(int); conf = d[f"{tag}_conf"].to_numpy(); p1 = d[f"{tag}_p1"].to_numpy(); prej = d[f"{tag}_prej"].to_numpy()
    has = d[f"{tag}_has"].to_numpy(); ship = d[f"{tag}_ship"].to_numpy().astype(int)
    usable = has & (arg >= 0) & (p1 > prej) & ~np.isnan(conf)
    called = np.where(usable, num2idx[np.clip(arg, 0, 63)], -1)
    b = np.clip(np.round(np.nan_to_num(conf) * 1000).astype(int), 0, mm.G_WDX)
    # --- does thresholding the raw prediction reproduce the default call?
    thr = np.full(64, 9.0)
    if model == "WDX4":
        for k, v in mm.WDX4_CUTS.items(): thr[k] = v[mm.WDX4_TIERS.index(99.0)]
    else:
        for k, v in mm.WDX10_CUTS.items(): thr[k] = v
    wd = np.isin(fc_arr, ["FC1", "FC4"])
    recon = np.where(usable & (conf >= thr[np.clip(arg, 0, 63)] - 1e-6), arg, -1)
    agree = (recon[wd] == ship[wd])
    say(f"{model}: default call reproduced from raw prediction + original thresholds for {100*agree.mean():.4f}% of {wd.sum():,} reads "
        f"(mismatches {int((~agree).sum()):,}; of which default call present but not reconstructed {int(((ship[wd] >= 0) & (recon[wd] < 0)).sum()):,}, "
        f"reconstructed but no default call {int(((ship[wd] < 0) & (recon[wd] >= 0)).sum()):,}, different barcode {int(((ship[wd] >= 0) & (recon[wd] >= 0) & (ship[wd] != recon[wd])).sum()):,})")
    say(f"   reads with adapter detected {int(has[wd].sum()):,}; with a usable barcode prediction {int(usable[wd].sum()):,}; reject class on top {int((has & ~usable)[wd].sum()):,}")
    for fc in mm.RUNS[model]:
        mfc = fc_arr == fc
        for sc, name in ((0, "species"), (1, "IVT")):
            m = mfc & ref & (scope_code == sc) & usable
            cube = np.zeros((4, 5, mm.G_WDX + 1), dtype=np.int64)
            np.add.at(cube, (exp[m], called[m], b[m]), 1)
            H[(model, fc, name)] = cube
        m = mfc & usable
        c2 = np.zeros((5, mm.G_WDX + 1), dtype=np.int64); np.add.at(c2, (called[m], b[m]), 1); HALL[(model, fc)] = c2
        # default calls, by truth, for the reference set: [scope][true, called 0..3 / 4 off / 5 none]
        for sc, name in ((0, "species"), (1, "IVT")):
            m = mfc & ref & (scope_code == sc)
            dc = np.where(ship[m] < 0, 5, num2idx[np.clip(ship[m], 0, 63)])
            t = np.zeros((4, 6), dtype=np.int64); np.add.at(t, (exp[m], dc), 1); H[(model, fc, name, "default")] = t
        dc = np.where(ship[mfc] < 0, 5, num2idx[np.clip(ship[mfc], 0, 63)]); HALL[(model, fc, "default")] = np.bincount(dc, minlength=6)

st_call = d.st_call.to_numpy().astype(int); q = d.st_q.to_numpy()
usable = (st_call != -1) & ~np.isnan(q)
called = np.where(st_call >= 0, st_call, mm.OFF)
b = np.clip(np.round(np.nan_to_num(q) * 10).astype(int), 0, mm.G_ST)
for fc in mm.RUNS["SeqTagger"]:
    mfc = fc_arr == fc
    for sc, name in ((0, "species"), (1, "IVT")):
        m = mfc & ref & (scope_code == sc) & usable
        cube = np.zeros((4, 5, mm.G_ST + 1), dtype=np.int64); np.add.at(cube, (exp[m], called[m], b[m]), 1); H[("SeqTagger", fc, name)] = cube
        m = mfc & ref & (scope_code == sc)
        dc = np.where(usable[m] & (q[m] >= mm.ST_DEFAULT_BASEQ), called[m], 5)
        t = np.zeros((4, 6), dtype=np.int64); np.add.at(t, (exp[m], dc), 1); H[("SeqTagger", fc, name, "default")] = t
    m = mfc & usable
    c2 = np.zeros((5, mm.G_ST + 1), dtype=np.int64); np.add.at(c2, (called[m], b[m]), 1); HALL[("SeqTagger", fc)] = c2
    dc = np.where(usable[mfc] & (q[mfc] >= mm.ST_DEFAULT_BASEQ), called[mfc], 5); HALL[("SeqTagger", fc, "default")] = np.bincount(dc, minlength=6)
    say(f"SeqTagger {fc}: reads with a call {int((mfc & usable).sum()):,} of {int(mfc.sum()):,}; baseQ range {np.nanmin(q[mfc]):.1f} to {np.nanmax(q[mfc]):.1f}")
    # binning check: baseQ >= 50 by value versus by bin
    say(f"   baseQ >= 50 by value {int((mfc & usable & (q >= 50)).sum()):,}; by bin >= 500 {int((mfc & usable & (b >= 500)).sum()):,}")

pickle.dump({"H": H, "HALL": HALL, "N": N, "NALL": NALL}, open(mm.CUBES, "wb"))
say(f"\nwrote {os.path.relpath(mm.CUBES, mm.ROOT)} for reference set {mm.REF_SET} ({time.time()-t0:.0f}s)")

# ------------------------------------------------------------ default-workflow fractions
say("\nDefault workflows, reference reads: in-panel / off-panel / not assigned (%)")
say("draft of the 28th Fig 2A: IVT in-panel SeqTagger 95.7, 95.5; WDX4 95.8, 95.7; WDX10 87.4, 88.2; species in-panel SeqTagger 86.7, 91.9; WDX4 91.6, 90.1; WDX10 80.6, 83.0")
rows = []
for model in mm.MODELS:
    for fc in mm.RUNS[model]:
        for name in ("IVT", "species"):
            t = H[(model, fc, name, "default")]; tot = t.sum()
            inp, off, non = t[:, :4].sum(), t[:, 4].sum(), t[:, 5].sum(); corr = np.trace(t[:, :4])
            rows.append(dict(model=model, fc=fc, scope=name, n=int(tot), in_panel=100*inp/tot, off_panel=100*off/tot, not_assigned=100*non/tot,
                             in_panel_precision=100*corr/inp, correct_of_all=100*corr/tot))
            say(f"  {model:<10}{fc}  {name:<8} n={tot:>9,}  in-panel {100*inp/tot:6.2f}  off-panel {100*off/tot:5.2f}  not assigned {100*non/tot:6.2f}   in-panel precision {100*corr/inp:6.3f}")
mm.write_table(pd.DataFrame(rows), "T01_default_fractions")
LOG.close()
