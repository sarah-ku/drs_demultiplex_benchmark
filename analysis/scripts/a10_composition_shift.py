"""Composition shift in silico. The species reads of one sample are thinned at random until that sample makes up a
chosen share of the library (10, 5, 2, 1 or 0.5%), in an otherwise unchanged library. IVT reads are left as they are. For each thinned library we record
(1) the precision of the rare sample's barcode at the published settings, for all three models, and
(2) for WarpDemuX, the precision achieved at a 99% and a 99.5% target by the IVT read-off and by the
    abundance-corrected rule, with sample sizes solved from the simultaneous equations (IVT normalisation) and, for comparison, by the first-order estimate.
Thinning is binomial, 20 random draws per case. The shipped thresholds at the 99 and 99.5% tiers are recorded in every
scenario as rule "shipped thresholds", and an equal-shares scenario (factor code 25: every sample thinned to the smallest one's size,
20 draws, every sample recorded in turn) is appended after the main loop so that the earlier draws are unchanged.
A cutoff is returned for every sample and every returned cutoff is scored;
'reached' keeps its meaning (a cutoff was returned, now always so) and 'within_reach' records whether the predicted precision at the
chosen cutoff reaches the target (mm_calib.meets); T80b/T81 carry within_reach(_pct) beside it.
Output: tables/T80_composition_shift.tsv. With the argument "equalised" only the equalised construction runs, into
tables/T80_composition_shift_equalised[_ivt_thinned].tsv (and the T80b/T81 summaries with the same tag)."""
import time, numpy as np, pandas as pd
import mm_common as mm, mm_calib as mc
t0 = time.time(); cubes = mm.load_cubes(); H, N = cubes["H"], cubes["N"]; rng = np.random.default_rng(7)
import sys
IVT_TOO = "ivt" in sys.argv[1:]                            # also thin the IVT reads of the thinned sample
EQUALISED = "equalised" in sys.argv[1:]                   # the equal-shares library as the base for every share (see the block below); only that block runs
TAG = ("_equalised" if EQUALISED else "") + ("_ivt_thinned" if IVT_TOO else "")
SHARES = [None, 10.0, 5.0, 2.0, 1.0, 0.5]; K = 20; rows = []          # None = as sequenced

def published_q(model):
    if model == "WDX4": return [int(round(mm.WDX4_CUTS[b][mm.WDX4_TIERS.index(99.0)] * 1000)) for b in mm.WDX_BC]
    if model == "WDX10": return [int(round(mm.WDX10_CUTS[b] * 1000)) for b in mm.WDX_BC]
    return [500] * 4

for model in ([] if EQUALISED else mm.MODELS):
    for fc in mm.RUNS[model]:
        S0 = H[(model, fc, "species")][:, :4, :].astype(np.int64); n0 = N[(fc, "species")].astype(np.int64); pq = published_q(model)
        for rare in range(4):
            for sh in SHARES:
                others = n0.sum() - n0[rare]
                f = 1.0 if sh is None else (sh / 100) * others / ((1 - sh / 100) * n0[rare])
                for k in range(K if f < 1 else 1):
                    S = S0.copy(); n = n0.copy()
                    if f < 1:
                        S[rare] = rng.binomial(S0[rare], f); n[rare] = S[rare].sum() + rng.binomial(n0[rare] - S0[rare].sum(), f)
                    share = 100 * n[rare] / n.sum(); cum = mm.suf(S.astype(float))
                    base = dict(model=model, fc=fc, rare_index=rare, rare_sample=mm.SPECIES_AT[fc][rare], factor=(0.0 if sh is None else sh), draw=k, share_of_library=share)
                    tot = cum[:, rare, pq[rare]].sum()
                    rows.append(dict(base, rule="published", target=np.nan, scope="rare sample", achieved=100 * cum[rare, rare, pq[rare]] / tot, reached=True, within_reach=True,
                                     retention=100 * sum(cum[rare, j, pq[j]] for j in range(4)) / n[rare]))
                    if model == "SeqTagger": continue
                    for T in (99.0, 99.5):                                                                      # the shipped thresholds at this tier, same accounting as the rules
                        if model == "WDX10" and T != 99.0: continue
                        sq = [int(round(mm.WDX4_CUTS[b][mm.WDX4_TIERS.index(T)] * 1000)) for b in mm.WDX_BC] if model == "WDX4" else pq
                        prec = [100 * cum[b, b, sq[b]] / cum[:, b, sq[b]].sum() for b in range(4)]; ret = [100 * sum(cum[b, j, sq[j]] for j in range(4)) / n[b] for b in range(4)]
                        rows.append(dict(base, rule="shipped thresholds", target=T, scope="rare sample", achieved=prec[rare], reached=True, within_reach=True, retention=ret[rare]))
                        rows.append(dict(base, rule="shipped thresholds", target=T, scope="other samples", achieved=float(np.mean([prec[b] for b in range(4) if b != rare])), reached=True, within_reach=True, retention=float(np.mean([ret[b] for b in range(4) if b != rare]))))
                    D = mc.Data(cubes, model); D.S = dict(D.S); D.nS = dict(D.nS); D.S[fc] = S.astype(float); D.nS[fc] = n.astype(float)
                    if IVT_TOO and f < 1:
                        D.I = dict(D.I); D.nI = dict(D.nI); I0 = cubes["H"][(model, fc, "IVT")][:, :4, :].astype(np.int64); nI0 = cubes["N"][(fc, "IVT")].astype(np.int64)
                        I1 = I0.copy(); nI1 = nI0.copy(); I1[rare] = rng.binomial(I0[rare], f); nI1[rare] = I1[rare].sum() + rng.binomial(nI0[rare] - I0[rare].sum(), f)
                        D.I[fc] = I1.astype(float); D.nI[fc] = nI1.astype(float)
                    for rule, ab, off, src in (("read-off", None, "observed", "own run"), ("abundance-corrected", "matrix", "observed", "own run"),
                                               ("abundance-corrected, first-order", "first-order", "observed", "own run"),
                                               ("conservative", "matrix", "plus1", "own run"), ("conservative, first-order", "first-order", "plus1", "own run"),
                                               ("upper limit", "matrix", "upper95", "own run"), ("upper limit, pooled IVT", "matrix", "upper95", "pooled")):
                        P, Gd = mc.predict(D, fc, "read-off" if ab is None else "abundance-corrected", src, abundance=ab or mc.SIZE_HOW, offtarget=off)
                        for T in (99.0, 99.5):
                            q = mc.select(P, Gd, T); ev = mc.evaluate(D, fc, q); met = mc.meets(P, q, T)
                            rows.append(dict(base, rule=rule, target=T, scope="rare sample", achieved=ev["precision"][rare], reached=(q[rare] is not None), within_reach=met[rare], retention=ev["retention"][rare]))
                            others = [b for b in range(4) if b != rare]
                            rows.append(dict(base, rule=rule, target=T, scope="other samples", achieved=float(np.mean([ev["precision"][b] for b in others])),
                                             reached=all(q[b] is not None for b in others), within_reach=all(met[b] for b in others), retention=float(np.mean([ev["retention"][b] for b in others]))))
        print(model, fc, f"{time.time()-t0:.0f}s")
# ---- equal shares: every sample thinned to the smallest one's size (factor code 25), K draws, every sample recorded in turn as "rare sample"
RULESET = (("read-off", None, "observed", "own run"), ("abundance-corrected", "matrix", "observed", "own run"), ("abundance-corrected, first-order", "first-order", "observed", "own run"),
           ("conservative", "matrix", "plus1", "own run"), ("conservative, first-order", "first-order", "plus1", "own run"), ("upper limit", "matrix", "upper95", "own run"), ("upper limit, pooled IVT", "matrix", "upper95", "pooled"))
for model in ([] if EQUALISED else mm.MODELS):
    for fc in mm.RUNS[model]:
        S0 = H[(model, fc, "species")][:, :4, :].astype(np.int64); n0 = N[(fc, "species")].astype(np.int64); pq = published_q(model); fe = n0.min() / n0
        for k in range(K):
            S = np.stack([rng.binomial(S0[a], fe[a]) for a in range(4)]); n = np.array([S[a].sum() + rng.binomial(n0[a] - S0[a].sum(), fe[a]) for a in range(4)]); cum = mm.suf(S.astype(float))
            shares = 100 * n / n.sum()
            for a in range(4):
                base = dict(model=model, fc=fc, rare_index=a, rare_sample=mm.SPECIES_AT[fc][a], factor=25.0, draw=k, share_of_library=shares[a])
                rows.append(dict(base, rule="published", target=np.nan, scope="rare sample", achieved=100 * cum[a, a, pq[a]] / cum[:, a, pq[a]].sum(), reached=True, within_reach=True, retention=100 * sum(cum[a, j, pq[j]] for j in range(4)) / n[a]))
            if model == "SeqTagger": continue
            for T in (99.0, 99.5):
                if model == "WDX10" and T != 99.0: continue
                sq = [int(round(mm.WDX4_CUTS[b][mm.WDX4_TIERS.index(T)] * 1000)) for b in mm.WDX_BC] if model == "WDX4" else pq
                prec = [100 * cum[b, b, sq[b]] / cum[:, b, sq[b]].sum() for b in range(4)]; ret = [100 * sum(cum[b, j, sq[j]] for j in range(4)) / n[b] for b in range(4)]
                for a in range(4):
                    base = dict(model=model, fc=fc, rare_index=a, rare_sample=mm.SPECIES_AT[fc][a], factor=25.0, draw=k, share_of_library=shares[a])
                    rows.append(dict(base, rule="shipped thresholds", target=T, scope="rare sample", achieved=prec[a], reached=True, within_reach=True, retention=ret[a]))
                    rows.append(dict(base, rule="shipped thresholds", target=T, scope="other samples", achieved=float(np.mean([prec[b] for b in range(4) if b != a])), reached=True, within_reach=True, retention=float(np.mean([ret[b] for b in range(4) if b != a]))))
            D = mc.Data(cubes, model); D.S = dict(D.S); D.nS = dict(D.nS); D.S[fc] = S.astype(float); D.nS[fc] = n.astype(float)
            if IVT_TOO:
                D.I = dict(D.I); D.nI = dict(D.nI); I0 = cubes["H"][(model, fc, "IVT")][:, :4, :].astype(np.int64); nI0 = cubes["N"][(fc, "IVT")].astype(np.int64)
                I1 = np.stack([rng.binomial(I0[a], fe[a]) for a in range(4)]); nI1 = np.array([I1[a].sum() + rng.binomial(nI0[a] - I0[a].sum(), fe[a]) for a in range(4)]); D.I[fc] = I1.astype(float); D.nI[fc] = nI1.astype(float)
            for rule, ab, off, src in RULESET:
                P, Gd = mc.predict(D, fc, "read-off" if ab is None else "abundance-corrected", src, abundance=ab or mc.SIZE_HOW, offtarget=off)
                for T in (99.0, 99.5):
                    q = mc.select(P, Gd, T); ev = mc.evaluate(D, fc, q); met = mc.meets(P, q, T)
                    for a in range(4):
                        base = dict(model=model, fc=fc, rare_index=a, rare_sample=mm.SPECIES_AT[fc][a], factor=25.0, draw=k, share_of_library=shares[a]); others = [b for b in range(4) if b != a]
                        rows.append(dict(base, rule=rule, target=T, scope="rare sample", achieved=ev["precision"][a], reached=(q[a] is not None), within_reach=met[a], retention=ev["retention"][a]))
                        rows.append(dict(base, rule=rule, target=T, scope="other samples", achieved=float(np.mean([ev["precision"][b] for b in others])), reached=all(q[b] is not None for b in others), within_reach=all(met[b] for b in others), retention=float(np.mean([ev["retention"][b] for b in others]))))
        print(model, fc, "equal shares", f"{time.time()-t0:.0f}s")

# ---- equalised mode: one construction for every share. Each draw first thins every sample to the smallest
# one's size (equal shares, 25% each; factor code 25 = no further thinning), then thins the chosen sample further to 10, 5, 2, 1 or
# 0.5% of that library, the other three samples staying equal and unchanged; with "ivt" the IVT reads are thinned the same way.
# In this mode the rules are also applied to SeqTagger: the same IVT normalisation on its baseQ grid (bins of 0.1 baseQ),
# giving one baseQ cutoff per barcode; its published setting is the single baseQ >= 50, recorded as "shipped thresholds" at the 99% target
# only. Every rule row also records the predicted precision at the chosen cutoff ("predicted") and the cutoff index.
if EQUALISED:
    for model in mm.MODELS:
        for fc in mm.RUNS[model]:
            S0 = H[(model, fc, "species")][:, :4, :].astype(np.int64); n0 = N[(fc, "species")].astype(np.int64); pq = published_q(model); fe = n0.min() / n0
            I0 = cubes["H"][(model, fc, "IVT")][:, :4, :].astype(np.int64); nI0 = cubes["N"][(fc, "IVT")].astype(np.int64)
            for rare in range(4):
                for sh in (25.0, 10.0, 5.0, 2.0, 1.0, 0.5):
                    for k in range(K):
                        S = np.stack([rng.binomial(S0[a], fe[a]) for a in range(4)]); n = np.array([S[a].sum() + rng.binomial(n0[a] - S0[a].sum(), fe[a]) for a in range(4)])
                        others = n.sum() - n[rare]; f = 1.0 if sh == 25.0 else (sh / 100) * others / ((1 - sh / 100) * n[rare])
                        if f < 1:
                            Sr = rng.binomial(S[rare], f); n[rare] = Sr.sum() + rng.binomial(n[rare] - S[rare].sum(), f); S[rare] = Sr
                        share = 100 * n[rare] / n.sum(); cum = mm.suf(S.astype(float))
                        base = dict(model=model, fc=fc, rare_index=rare, rare_sample=mm.SPECIES_AT[fc][rare], factor=sh, draw=k, share_of_library=share)
                        tot = cum[:, rare, pq[rare]].sum()
                        rows.append(dict(base, rule="published", target=np.nan, scope="rare sample", achieved=100 * cum[rare, rare, pq[rare]] / tot, reached=True, within_reach=True,
                                         retention=100 * sum(cum[rare, j, pq[j]] for j in range(4)) / n[rare]))
                        for T in (99.0, 99.5):
                            if model in ("WDX10", "SeqTagger") and T != 99.0: continue                  # one published setting each (WDX10 nominal 99%; SeqTagger baseQ >= 50)
                            sq = [int(round(mm.WDX4_CUTS[b][mm.WDX4_TIERS.index(T)] * 1000)) for b in mm.WDX_BC] if model == "WDX4" else pq
                            prec = [100 * cum[b, b, sq[b]] / cum[:, b, sq[b]].sum() for b in range(4)]; ret = [100 * sum(cum[b, j, sq[j]] for j in range(4)) / n[b] for b in range(4)]
                            rows.append(dict(base, rule="shipped thresholds", target=T, scope="rare sample", achieved=prec[rare], reached=True, within_reach=True, retention=ret[rare]))
                            rows.append(dict(base, rule="shipped thresholds", target=T, scope="other samples", achieved=float(np.mean([prec[b] for b in range(4) if b != rare])), reached=True, within_reach=True, retention=float(np.mean([ret[b] for b in range(4) if b != rare]))))
                        D = mc.Data(cubes, model); D.S = dict(D.S); D.nS = dict(D.nS); D.S[fc] = S.astype(float); D.nS[fc] = n.astype(float)
                        if IVT_TOO:
                            D.I = dict(D.I); D.nI = dict(D.nI); I1 = np.stack([rng.binomial(I0[a], fe[a]) for a in range(4)]); nI1 = np.array([I1[a].sum() + rng.binomial(nI0[a] - I0[a].sum(), fe[a]) for a in range(4)])
                            if f < 1: Ir = rng.binomial(I1[rare], f); nI1[rare] = Ir.sum() + rng.binomial(nI1[rare] - I1[rare].sum(), f); I1[rare] = Ir
                            D.I[fc] = I1.astype(float); D.nI[fc] = nI1.astype(float)
                        for rule, ab, off, src in RULESET:
                            P, Gd = mc.predict(D, fc, "read-off" if ab is None else "abundance-corrected", src, abundance=ab or mc.SIZE_HOW, offtarget=off)
                            for T in (99.0, 99.5):
                                q = mc.select(P, Gd, T); ev = mc.evaluate(D, fc, q); met = mc.meets(P, q, T); others_ = [b for b in range(4) if b != rare]
                                pred = [float(P[b][q[b]]) if (q[b] is not None and np.isfinite(P[b][q[b]])) else np.nan for b in range(4)]          # the method's own prediction at the chosen cutoffs
                                rows.append(dict(base, rule=rule, target=T, scope="rare sample", achieved=ev["precision"][rare], predicted=pred[rare], reached=(q[rare] is not None), within_reach=met[rare], retention=ev["retention"][rare], cutoff=q[rare]))
                                rows.append(dict(base, rule=rule, target=T, scope="other samples", achieved=float(np.mean([ev["precision"][b] for b in others_])), predicted=float(np.nanmean([pred[b] for b in others_])), reached=all(q[b] is not None for b in others_), within_reach=all(met[b] for b in others_), retention=float(np.mean([ev["retention"][b] for b in others_]))))
            print(model, fc, "equalised", f"{time.time()-t0:.0f}s")
t = pd.DataFrame(rows); mm.write_table(t, "T80_composition_shift" + TAG)
t["dev"] = t.achieved - t.target
g = t[(t.rule != "published") & (t.scope == "rare sample")].groupby(["rule", "target", "factor"], sort=False).agg(share=("share_of_library", "mean"), achieved=("achieved", "mean"), lowest=("achieved", "min"),
      mean_abs_dev=("dev", lambda v: np.mean(np.abs(v))), short=("dev", lambda v: 100 * np.mean(v < -0.25)), reached=("reached", lambda v: 100 * np.mean(v)), within_reach=("within_reach", lambda v: 100 * np.mean(v)), retention=("retention", "mean")).round(2)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200); print(g.to_string())
print(t[t.rule == "published"].groupby(["model", "factor"], sort=False).agg(share=("share_of_library", "mean"), precision=("achieved", "mean"), lowest=("achieved", "min")).round(2).to_string())
o = t[(t.rule != "published") & (t.scope == "other samples")].groupby(["rule", "target", "factor"], sort=False).agg(mean_abs_dev=("dev", lambda v: np.mean(np.abs(v))), achieved=("achieved", "mean")).round(2)
print(o.to_string())

# summary by combination of model, run and sample (16 per share); the 20 draws of a combination are averaged
r = t[(t.rule != "published") & (t.scope == "rare sample")]
c = r.groupby(["target", "rule", "factor", "model", "fc", "rare_sample"], sort=False).agg(share=("share_of_library", "mean"), returned=("reached", "mean"), within_reach=("within_reach", "mean"), achieved=("achieved", lambda x: np.nan), retention=("retention", "mean")).reset_index()
ok = r[r.reached].groupby(["target", "rule", "factor", "model", "fc", "rare_sample"], sort=False).agg(achieved_ok=("achieved", "mean"), retention_ok=("retention", "mean")).reset_index()
c = c.drop(columns=["achieved", "retention"]).merge(ok, how="left"); c["cutoff_returned"] = c.returned >= 0.5; c["dev"] = c.achieved_ok - c.target
def summ(g):
    s_ = g[g.cutoff_returned]
    return pd.Series(dict(share=g.share.mean(), combinations=len(g), cutoff_returned=int(g.cutoff_returned.sum()), cutoff_found_pct=100 * g.cutoff_returned.mean(), within_reach_pct=100 * g.within_reach.mean(),
                          achieved_mean=s_.achieved_ok.mean() if len(s_) else np.nan, achieved_min=s_.achieved_ok.min() if len(s_) else np.nan,
                          short=int((s_.dev < -0.25).sum()), short_pct=100 * (s_.dev < -0.25).mean() if len(s_) else np.nan, short_gt_1=int((s_.dev < -1).sum()),
                          short_gt_1_pct=100 * (s_.dev < -1).mean() if len(s_) else np.nan, retention=s_.retention_ok.mean() if len(s_) else np.nan, n=len(g)))
mm.write_table(c, "T80b_composition_shift_by_combination" + TAG)
out = c.groupby(["target", "rule", "factor"], sort=False).apply(summ, include_groups=False).reset_index(); mm.write_table(out, "T81_composition_shift_summary" + TAG)
print(out[out.rule.isin(["read-off", "abundance-corrected", "conservative", "conservative, first-order", "abundance-corrected, first-order"])].drop(columns=["n", "cutoff_found_pct", "short_pct", "short_gt_1_pct"]).round(2).to_string(index=False))
