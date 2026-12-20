"""Spike-in calibration rules, all operating on the count cubes (see 02_cubes.py).

Notation.  cube[a, b, k]: reference reads with true panel index a, called b, score bin k.
A cutoff q keeps bins >= q.  'cum' = counts at or above each grid point.
Every rule returns a predicted cumulative-precision curve P[b, q] (per called barcode b) and a guard
count G[b, q]; the selected cutoff is the lowest q with G >= MIN_CALLS and P >= target.
Species truth labels are never used to select a cutoff, only to score it.
The spike-in counts behind every cutoff carry an evidence prior (shrink_cum: SHRINK_K pseudo-events at the
rate of the nearest stretch holding SHRINK_K misassigned calls; exact where the evidence is there). The prior enters through
Data.rates, so it shapes the abundance-corrected and combined rules; the read-off and density-weighted rules work on the counts as
observed. The conservative variant (offtarget='plus1') adds its read on top of the prior. select() returns the lowest cutoff whose
prediction reaches the request or, where none does, the cutoff with the highest prediction (ties to the loosest; no tolerance, the trade-off against retention is described by the curves, not built into the rule), and meets() reports
whether the prediction at the chosen cutoff reaches the target. local_precision() is the per-bin estimate the combined rule and the
greedy allocation curve (a22) order on.
"""
import numpy as np
import mm_common as mm

MIN_CALLS = 100
RULES = ["read-off", "density-weighted", "abundance-corrected", "combined"]
SOURCES = ["own run", "other run", "pooled", "averaged"]
SHRINK_K = 10      # pseudo-events of the evidence prior behind every cutoff; None reproduces the raw counts
SIZE_HOW = "matrix"  # default estimate of the sample sizes: the four simultaneous equations calls = rates x sizes solved;
                     # "first-order" (calls / own-barcode IVT rate, the leaks ignored) reproduces versions E and F


def shrink_cum(C, K=None):
    """Cumulative spike-in counts [a, b, q] with the evidence prior. For source barcode a and cutoff q, let M and N be the misassigned
    and in-panel spike-in calls of a at or above q and g the misassignment rate over the stretch reaching down from q to the last cutoff
    that still has K misassigned calls above it. The misassigned count above q is estimated as (M + K) / (N + K / g) * N, split among
    the destinations by that stretch's shares; the correct count is N minus it. Wherever M >= K this reproduces the counts exactly."""
    K = SHRINK_K if K is None else K
    SI = mm.suf(C)
    if not K:
        return SI
    G = C.shape[-1]; out = np.zeros(SI.shape, float)
    for a in range(C.shape[0]):
        Nc = SI[a].sum(0); Mc = Nc - SI[a, a]
        kmax = int(np.flatnonzero(Mc >= K).max()) if (Mc >= K).any() else 0
        kw = np.minimum(np.arange(G), kmax); Nw, Mw = Nc[kw], Mc[kw]
        with np.errstate(divide="ignore", invalid="ignore"):
            g_reg = np.where(Nw > 0, Mw / np.maximum(Nw, 1), 0.0)
            g = np.where((g_reg > 0) & (Nc > 0), (Mc + K) / (Nc + K / np.where(g_reg > 0, g_reg, 1.0)), 0.0)
        Mh = g * Nc; win = SI[a][:, kw].copy(); win[a] = 0; s = win.sum(0)
        share = np.where(s > 0, win / np.where(s > 0, s, 1.0), 0.0)
        out[a] = Mh[None, :] * share; out[a, a] = Nc - Mh
    return out


def local_from_cum(Sc):
    """Per-bin counts from counts at or above each grid point."""
    return Sc - np.concatenate([Sc[..., 1:], np.zeros(Sc.shape[:-1] + (1,))], axis=-1)



def pava(v, w):
    """Weighted isotonic (non-decreasing) regression by pool-adjacent-violators."""
    me, wt, cn = [], [], []
    for vi, wi in zip(v, w):
        cm, cw, cc = float(vi), float(wi), 1
        while me and me[-1] >= cm:
            pm, pw, pc = me.pop(), wt.pop(), cn.pop()
            cm, cw, cc = (pm * pw + cm * cw) / (pw + cw), cw + pw, cc + pc
        me.append(cm); wt.append(cw); cn.append(cc)
    return np.repeat(me, cn)


def iso(n, c):
    """Isotonic fit of c/n on the grid, weighted by n, interpolated across empty bins."""
    G = len(n); m = n > 0
    if not m.any():
        return np.full(G, np.nan)
    pos = np.arange(G)[m]
    return np.clip(np.interp(np.arange(G), pos, pava(c[m] / n[m], n[m])), 0, 1)


def other(model, fc):
    a, b = mm.RUNS[model]
    return b if fc == a else a


def source_runs(model, fc, source):
    return {"own run": [fc], "other run": [other(model, fc)], "pooled": list(mm.RUNS[model]),
            "averaged": list(mm.RUNS[model])}[source]


class Data:
    """Holds IVT cubes (possibly resampled) and species cubes for one model."""

    def __init__(self, cubes, model, ivt=None):
        self.model = model
        self.runs = mm.RUNS[model]
        self.I = {fc: (cubes["H"][(model, fc, "IVT")][:, :4, :] if ivt is None else ivt[fc]).astype(float) for fc in self.runs}
        self.S = {fc: cubes["H"][(model, fc, "species")][:, :4, :].astype(float) for fc in self.runs}
        self.nI = {fc: cubes["N"][(fc, "IVT")].astype(float) for fc in self.runs}
        self.nS = {fc: cubes["N"][(fc, "species")].astype(float) for fc in self.runs}
        self.G = self.I[self.runs[0]].shape[-1]

    # ---- spike-in side
    def ivt(self, fcs):
        return sum(self.I[f] for f in fcs), sum(self.nI[f] for f in fcs)

    def rates(self, model, fc, source, cumulative=True):
        """R[a, b, q]: share of spike-in reads of true a that are called b (at or above q if cumulative)."""
        fcs = source_runs(model, fc, source)
        cum = lambda C: shrink_cum(C)
        loc = lambda C: local_from_cum(shrink_cum(C))
        if source == "averaged":
            parts = []
            for f in fcs:
                C, n = self.ivt([f]); parts.append((cum(C) if cumulative else loc(C)) / n[:, None, None])
            return sum(parts) / len(parts)
        C, n = self.ivt(fcs)
        return (cum(C) if cumulative else loc(C)) / n[:, None, None]

    def local_fit(self, fc_list, b):
        C, _ = self.ivt(fc_list)
        return iso(C[:, b, :].sum(0), C[b, b, :])

    # ---- species side (label-free quantities only)
    def species_calls(self, fc):
        """nS[b, k]: species reads called b in bin k, whatever their truth."""
        return self.S[fc].sum(0)

    def abundance(self, fc, R0, how=None):
        """Estimated size of each sample from the library's own calls. R0[a, b] = rates at cutoff 0. how=None takes SIZE_HOW:
        "matrix" solves calls[b] = sum_a size[a] R0[a, b]; "first-order" is its diagonal approximation calls[b] / R0[b, b].
        self.calls_override[fc], if set, replaces the number of species reference reads assigned to each barcode."""
        how = SIZE_HOW if how is None else how
        m = self.species_calls(fc).sum(1)
        if getattr(self, "calls_override", None) and fc in self.calls_override:
            m = np.asarray(self.calls_override[fc], float)
        if how == "first-order":
            return m / np.diag(R0)
        if how == "calls":
            return m.copy()
        if how == "matrix":
            return np.linalg.solve(R0.T, m)          # m[b] = sum_a pi[a] R0[a, b]
        if how == "true":
            return self.nS[fc].copy()                # benchmark only
        raise ValueError(how)


def _offtarget_adjust(K, how):
    """K[a, b, q]: cumulative IVT counts. Returns counts in which the OFF-target entries (a != b) are replaced by a
    conservative value: 'plus1' adds one read; 'upper95' is the one-sided 95% Poisson upper limit (3.0 when K = 0)."""
    if how == "observed":
        return K
    from scipy.stats import chi2
    A = K.copy(); off = ~np.eye(K.shape[0], dtype=bool)
    A[off] = K[off] + 1.0 if how == "plus1" else chi2.ppf(0.95, 2 * (K[off] + 1.0)) / 2.0
    return A


def predict(D, fc, rule, source="own run", abundance=None, offtarget="observed"):
    model = D.model; abundance = SIZE_HOW if abundance is None else abundance
    nS = D.species_calls(fc); NS = mm.suf(nS)
    fcs = source_runs(model, fc, source)
    P = np.full((4, D.G), np.nan); Gd = NS.copy()
    with np.errstate(invalid="ignore", divide="ignore"):
        if rule == "read-off":
            C, _ = D.ivt(fcs)
            if source == "averaged":
                raise ValueError("read-off is defined on one spike-in pool")
            tot = mm.suf(C.sum(0)); cor = mm.suf(np.stack([C[b, b] for b in range(4)]))
            P = np.where(tot > 0, 100 * cor / tot, np.nan); Gd = tot
        elif rule == "density-weighted":
            for b in range(4):
                L = np.mean([D.local_fit([f], b) for f in fcs], axis=0) if source == "averaged" else D.local_fit(fcs, b)
                P[b] = np.where(NS[b] > 0, 100 * mm.suf(nS[b] * L) / NS[b], np.nan)
        elif rule in ("abundance-corrected", "combined"):
            R = D.rates(model, fc, source, cumulative=True)
            pi = D.abundance(fc, R[:, :, 0], abundance)
            if offtarget != "observed" and source != "averaged":
                C, n = D.ivt(fcs); R = _offtarget_adjust(shrink_cum(C), offtarget) / n[:, None, None]      # the margin on top of the prior
            if rule == "abundance-corrected":
                exp_calls = pi[:, None, None] * R                       # [a, b, q]
                tot = exp_calls.sum(0); cor = np.stack([exp_calls[b, b] for b in range(4)])
                P = np.where(tot > 0, 100 * cor / tot, np.nan)
            else:
                L = local_precision(D, fc, source, abundance)
                for b in range(4):
                    P[b] = np.where(NS[b] > 0, 100 * mm.suf(nS[b] * L[b]) / NS[b], np.nan)
        else:
            raise ValueError(rule)
    return P, Gd


def local_precision(D, fc, source="own run", abundance=None):
    """L[b, k]: estimated precision of the calls to b in confidence bin k, from the sample sizes times the per-bin spike-in rates
    (with the prior), made monotone within each barcode by isotonic regression. The combined rule integrates it over the run's own
    call density; the greedy allocation curve (a22_greedy_curves.py) removes slices in its order."""
    model = D.model; abundance = SIZE_HOW if abundance is None else abundance
    R = D.rates(model, fc, source, cumulative=True); pi = D.abundance(fc, R[:, :, 0], abundance)
    e = pi[:, None, None] * D.rates(model, fc, source, cumulative=False)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.stack([iso(e[:, b, :].sum(0), e[b, b, :]) for b in range(4)])


def select(P, Gd, target, fallback=True):
    """Lowest cutoff per barcode whose predicted precision reaches the target with at least MIN_CALLS calls behind it. Where no cutoff
    does, the cutoff with the highest predicted precision (ties to the loosest), so the cutoff never loosens as the request rises;
    fallback=False restores the old behaviour (None when the target is out of reach). None only when no cutoff has MIN_CALLS calls."""
    q = []
    for b in range(P.shape[0]):
        pb = np.where((Gd[b] >= MIN_CALLS) & np.isfinite(P[b]), P[b], -np.inf)
        if not np.isfinite(pb.max()):
            q.append(None); continue
        ok = pb >= target
        q.append(int(np.argmax(ok)) if ok.any() else (int(np.argmax(pb)) if fallback else None))
    return q


def meets(P, q, target):
    """Whether each barcode's predicted precision at its cutoff reaches the target."""
    return [x is not None and bool(np.isfinite(P[b][x])) and bool(P[b][x] >= target) for b, x in enumerate(q)]


def evaluate(D, fc, q):
    """Score per-barcode cutoffs q on the species reads of run fc. Returns per-barcode and run-level results."""
    S = D.S[fc]; cumS = mm.suf(S)
    out = {"precision": [], "calls": [], "correct": [], "reached": []}
    qq = [D.G - 1 if x is None else x for x in q]
    for b in range(4):
        tot = cumS[:, b, qq[b]].sum(); cor = cumS[b, b, qq[b]]
        out["precision"].append(100 * cor / tot if tot > 0 else np.nan); out["calls"].append(tot); out["correct"].append(cor)
        out["reached"].append(q[b] is not None)                                   # a cutoff was returned; whether it meets the target: meets()
    kept_by_origin = np.array([sum(cumS[a, b, qq[b]] for b in range(4)) for a in range(4)])
    out["retention"] = list(100 * kept_by_origin / D.nS[fc])                 # per origin (sample)
    out["run_precision"] = 100 * sum(out["correct"]) / sum(out["calls"])
    out["run_retention"] = 100 * kept_by_origin.sum() / D.nS[fc].sum()
    return out


def resample_ivt(D, rng):
    """Multinomial resampling of each run's spike-in reads, within true barcode (uncalled reads included)."""
    new = {}
    for fc in D.runs:
        c = np.zeros_like(D.I[fc])
        for a in range(4):
            flat = D.I[fc][a].ravel(); n = int(D.nI[fc][a])
            p = np.append(flat, n - flat.sum()) / n
            c[a] = rng.multinomial(n, p)[:-1].reshape(D.I[fc][a].shape)
        new[fc] = c
    return new


def greedy_allocation(order_key, n_sb, c_sb, nS_tot):
    """Per-barcode cutoffs raised one occupied bin at a time. order_key[b, k] is the key of slice (b, k): the lowest key goes first,
    ties by bin then barcode. n_sb[b, k]: species reads called b in bin k; c_sb: the correct ones; nS_tot: species reads of the run.
    Returns retention (%), precision (%) and the cutoff vector after every step, the first entry being no cutoff at all."""
    nb, G = n_sb.shape; ptr = np.zeros(nb, int); K = n_sb.sum(); TP = c_sb.sum(); R, P, Q = [100 * K / nS_tot], [100 * TP / K], [ptr.copy()]; nxt = [None] * nb
    def advance(b):
        k = ptr[b]
        while k < G and n_sb[b, k] == 0: k += 1
        nxt[b] = k if k < G else None
    for b in range(nb): advance(b)
    while any(x is not None for x in nxt) and K > 0:
        key, k, b = min((order_key[b, nxt[b]], nxt[b], b) for b in range(nb) if nxt[b] is not None)
        K -= n_sb[b, k]; TP -= c_sb[b, k]; ptr[b] = k + 1; advance(b)
        if K > 0: R.append(100 * K / nS_tot); P.append(100 * TP / K); Q.append(np.minimum(ptr, G - 1).copy())
    return np.array(R), np.array(P), np.array(Q)


def grid_to_score(model, q):
    if q is None:
        return None
    return q / 10.0 if model == "SeqTagger" else q / 1000.0


def curves(D, fc, rule, source="own run"):
    """Per barcode: share of its assigned species reads kept at each cutoff (label-free), achieved precision (labels) and
    predicted precision (the rule). ok marks cutoffs with at least MIN_CALLS reads kept."""
    P, _ = predict(D, fc, rule, source); cumS = mm.suf(D.S[fc]); out = {}
    for b in range(4):
        tot = cumS[:, b, :].sum(0)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[b] = dict(kept=100 * tot / max(tot[0], 1), achieved=np.where(tot > 0, 100 * cumS[b, b, :] / np.maximum(tot, 1), np.nan), predicted=P[b], ok=tot >= MIN_CALLS)
    return out
