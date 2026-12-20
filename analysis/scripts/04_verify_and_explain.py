"""(1) Per-read verification of the abundance-corrected rule: no count cubes, direct boolean masks on reads. It re-derives the
    prediction from the counts as observed; at the 99 and 99.5% targets it covers, the evidence prior leaves every
    count behind the chosen cutoffs unchanged on these data, so the cutoffs must agree with T60.
(2) Robustness to the binning convention: exact thresholds conf >= c on a 0.001 grid.
(3) Why pooled spike-ins do better: size-matched resampling, and rate errors against species rates.
Outputs: tables/T63_verification.txt, T64_pooling_explained.tsv, T65_rate_agreement.tsv"""
import os, time
import numpy as np, pandas as pd
import mm_common as mm, mm_calib as mc
t0 = time.time()
cubes = mm.load_cubes()
per = pd.read_csv(os.path.join(mm.TAB, "T60_calibration_per_sample.tsv"), sep="\t")
out = open(os.path.join(mm.TAB, "T63_verification.txt"), "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n"); out.flush()

cols = ["fc", "scope", "exp", "ref"] + [f"{t}_{k}" for t in ("w4", "w10") for k in ("has", "arg", "conf", "p1", "prej")]
d = mm.load(cols, ref_only=True, fcs=["FC1", "FC4"])
num2idx = {b: i for i, b in enumerate(mm.WDX_BC)}
say("(1) PER-READ VERIFICATION, abundance-corrected, own-run spike-ins. 'cube' = value from the count-cube implementation.")
say(f"{'model':<7}{'run':<5}{'target':>7} {'barcode':<8}{'cutoff':>8}{'cube':>8}{'achieved':>10}{'cube':>9}{'  exact-threshold cutoff':>25}{'achieved':>10}")
maxdiff = 0.0; n_same_cut = 0; n_cases = 0; exact_rows = []
for model, tag in mm.TAG.items():
    for fc in ("FC1", "FC4"):
        x = d[d.fc == fc]
        conf = x[f"{tag}_conf"].to_numpy(); arg = x[f"{tag}_arg"].to_numpy()
        usable = x[f"{tag}_has"].to_numpy() & (x[f"{tag}_p1"].to_numpy() > x[f"{tag}_prej"].to_numpy()) & ~np.isnan(conf) & np.isin(arg, mm.WDX_BC)
        called = np.array([num2idx.get(int(v), -1) for v in arg]); called[~usable] = -1
        true = x.exp.to_numpy().astype(int); isI = (x.scope == "IVT").to_numpy(); isS = ~isI
        binv = np.round(conf * 1000)
        nI = np.array([(isI & (true == a)).sum() for a in range(4)], float)
        sens = np.array([(isI & (true == a) & (called == a)).sum() for a in range(4)]) / nI
        calls = np.array([(isS & (called == a)).sum() for a in range(4)], float)
        pi = calls / sens
        for T in (99.0, 99.5):
            for b in range(4):
                res = {}
                for mode in ("binned", "exact"):
                    sel = None
                    ivt_b = [np.sort((binv if mode == "binned" else conf * 1000)[isI & (true == a) & (called == b)]) for a in range(4)]
                    spc_b = np.sort((binv if mode == "binned" else conf * 1000)[isS & (called == b)])
                    spc_ok = np.sort((binv if mode == "binned" else conf * 1000)[isS & (called == b) & (true == b)])
                    for j in range(0, 1001):
                        k = np.array([len(v) - np.searchsorted(v, j, "left") for v in ivt_b], float)     # spike-in reads at or above j
                        tp = pi[b] * k[b] / nI[b]; fp = sum(pi[a] * k[a] / nI[a] for a in range(4) if a != b)
                        ns = len(spc_b) - np.searchsorted(spc_b, j, "left")
                        if ns >= 100 and tp + fp > 0 and 100 * tp / (tp + fp) >= T:
                            sel = j; break
                    if sel is None: sel = 1000
                    ns = len(spc_b) - np.searchsorted(spc_b, sel, "left"); ok = len(spc_ok) - np.searchsorted(spc_ok, sel, "left")
                    res[mode] = (sel / 1000, 100 * ok / ns)
                ref_row = per[(per.model == model) & (per.fc == fc) & (per.rule == "abundance-corrected") & (per.source == "own run") & (per.target == T) & (per.panel_index == b)].iloc[0]
                maxdiff = max(maxdiff, abs(res["binned"][1] - ref_row.achieved)); n_same_cut += int(abs(res["binned"][0] - ref_row.cutoff) < 1e-9); n_cases += 1
                exact_rows.append(dict(model=model, fc=fc, target=T, panel_index=b, binned_dev=res["binned"][1] - T, exact_dev=res["exact"][1] - T))
                say(f"{model:<7}{fc:<5}{T:>7.1f} {mm.PANEL_LABELS['WarpDemuX'][b]:<8}{res['binned'][0]:>8.3f}{ref_row.cutoff:>8.3f}{res['binned'][1]:>10.3f}{ref_row.achieved:>9.3f}{res['exact'][0]:>25.3f}{res['exact'][1]:>10.3f}")
ex = pd.DataFrame(exact_rows)
say(f"\n  same cutoff in {n_same_cut} of {n_cases} cases; largest difference in achieved precision {maxdiff:.6f} points")
say(f"  mean error per sample: per-read binned {ex.groupby(['model','target']).binned_dev.apply(lambda v: np.mean(np.abs(v))).mean():.3f}; "
    f"exact thresholds {ex.groupby(['model','target']).exact_dev.apply(lambda v: np.mean(np.abs(v))).mean():.3f}; "
    f"short by > 0.25: binned {int((ex.binned_dev < -0.25).sum())}, exact {int((ex.exact_dev < -0.25).sum())} of {len(ex)}")
del d

# ------------------------------------------------------------------ (3a) size-matched resampling
say("\n(3a) SIZE-MATCHED RESAMPLING. Each draw takes, per true barcode, as many spike-in reads as the run's OWN pool holds,")
say("     from the own pool, the other run's pool, or both pooled. If pooling helps only through read count, the three agree.")
rng = np.random.default_rng(42); B = 300; rows = []
for model in ("WDX4", "WDX10"):
    D0 = mc.Data(cubes, model)
    for fc in D0.runs:
        ot = mc.other(model, fc)
        pools = {"own run": (D0.I[fc], D0.nI[fc]), "other run": (D0.I[ot], D0.nI[ot]), "pooled": (D0.I[fc] + D0.I[ot], D0.nI[fc] + D0.nI[ot])}
        for src, (C, n) in pools.items():
            for size_label, size in (("own size", D0.nI[fc]), ("full size", n)):
                devs = {99.0: [], 99.5: []}
                for _ in range(B):
                    c = np.zeros_like(C)
                    for a in range(4):
                        flat = C[a].ravel(); p = np.append(flat, n[a] - flat.sum()) / n[a]
                        c[a] = rng.multinomial(int(size[a]), p)[:-1].reshape(C[a].shape)
                    D = mc.Data(cubes, model, ivt={fc: c, ot: D0.I[ot]}); D.nI = {fc: size.astype(float), ot: D0.nI[ot]}
                    P, Gd = mc.predict(D, fc, "abundance-corrected", "own run")
                    for T in devs:
                        ev = mc.evaluate(D, fc, mc.select(P, Gd, T)); devs[T].append(np.array(ev["precision"]) - T)
                for T, v in devs.items():
                    v = np.array(v)
                    rows.append(dict(model=model, fc=fc, target=T, pool=src, size=size_label, reads=int(size.sum()), mean_abs_dev=np.mean(np.abs(v)),
                                     bias=np.mean(v), sd_within_sample=np.mean(np.std(v, axis=0)), short_gt_0p25=100 * np.mean(v < -0.25)))
sm = pd.DataFrame(rows); mm.write_table(sm, "T64_pooling_explained")
agg = sm.groupby(["pool", "size"], sort=False)[["mean_abs_dev", "bias", "sd_within_sample", "short_gt_0p25"]].mean()
say(agg.round(3).to_string())
say("  (mean over WDX4 and WDX10, both runs, targets 99 and 99.5; 'bias' = mean signed deviation; 'sd' = spread across draws within a sample)")
for fc in ("FC1", "FC4"):
    say(f"\n  deployed on {fc}:"); say(sm[sm.fc == fc].groupby(["pool", "size"], sort=False)[["reads", "mean_abs_dev", "bias", "sd_within_sample", "short_gt_0p25"]].mean().round(3).to_string())

# ------------------------------------------------------------------ (3b) rate agreement with species
say("\n(3b) SPIKE-IN RATES AGAINST SPECIES RATES (species truth; benchmark only). Off-target pairs, cutoff 0 and 0.2.")
rows = []
for model in ("WDX4", "WDX10"):
    D = mc.Data(cubes, model)
    for fc in D.runs:
        RS = mm.suf(D.S[fc]) / D.nS[fc][:, None, None]
        for src in ("own run", "other run", "pooled"):
            fcs = mc.source_runs(model, fc, src); C, n = D.ivt(fcs); K = mm.suf(C); R = K / n[:, None, None]
            for q in (0, 200):
                for a in range(4):
                    for b in range(4):
                        rows.append(dict(model=model, fc=fc, source=src, cutoff=q / 1000, true=a, called=b, on_target=(a == b), ivt_reads=K[a, b, q],
                                         ivt_rate=100 * R[a, b, q], species_rate=100 * RS[a, b, q]))
ra = pd.DataFrame(rows); ra["log2_ratio"] = np.log2(ra.ivt_rate / ra.species_rate); mm.write_table(ra, "T65_rate_agreement")
off = ra[~ra.on_target].copy(); off["sq"] = (np.log(off.ivt_rate / off.species_rate)) ** 2; off["poisson_var"] = 1 / off.ivt_reads
t = off.groupby(["source", "cutoff"], sort=False).apply(lambda g: pd.Series(dict(
        pairs=len(g), median_reads=g.ivt_reads.median(), rms_log_error=np.sqrt(g.sq.mean()), expected_from_sampling=np.sqrt(g.poisson_var.mean()),
        excess=np.sqrt(max(g.sq.mean() - g.poisson_var.mean(), 0)), mean_log2_ratio=g.log2_ratio.mean(), within_1p25_fold=100 * np.mean(np.abs(g.log2_ratio) < np.log2(1.25)))), include_groups=False)
say(t.round(3).to_string())
say("  rms_log_error: root-mean-square of ln(spike-in rate / species rate). expected_from_sampling: what Poisson noise in the spike-in")
say("  counts alone would give. excess: the part not explained by sampling, i.e. real spike-in versus species differences.")
on = ra[ra.on_target & (ra.cutoff == 0)]
say("\n  on-target (sensitivity), spike-in minus species, points:"); say(on.assign(diff=on.ivt_rate - on.species_rate).groupby("source", sort=False)["diff"].agg(["mean", "min", "max"]).round(2).to_string())
say(f"\ndone in {time.time()-t0:.0f}s"); out.close()
