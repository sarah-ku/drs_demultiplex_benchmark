"""Run-level tests of the difference between WDX4 and SeqTagger with no cutoff, in retention and in correctly
assigned reads. The run (flow cell) is the unit: two runs per tool. Exact permutation test on the difference of
means over the six assignments of the four runs to two tools, and Welch's t-test. Output: tables/T97_run_level_tests.tsv."""
import itertools, numpy as np, pandas as pd
from scipy import stats
import mm_common as mm
pt = pd.read_csv(mm.TAB + "/T51_operating_points.tsv", sep="\t")
x = pt[(pt.scope == "species") & (pt.setting == "no cutoff")].set_index(["model", "fc"])


def perm(a, b):
    obs = a.mean() - b.mean(); allv = np.concatenate([a, b]); ds = []
    for idx in itertools.combinations(range(len(allv)), len(a)):
        ds.append(allv[list(idx)].mean() - np.delete(allv, list(idx)).mean())
    ds = np.abs(np.array(ds)); return obs, float(np.mean(ds >= abs(obs) - 1e-9)), len(ds), int(np.sum(ds > abs(obs) + 1e-9))


rows, v = [], {}
for col in ("retention", "recall"):
    a = x.loc["WDX4"][col].to_numpy(); b = x.loc["SeqTagger"][col].to_numpy()
    t, p = stats.ttest_ind(a, b, equal_var=False); obs, pp, n, more_extreme = perm(a, b)
    rows.append(dict(quantity=col, WDX4_run1=a[0], WDX4_run2=a[1], SeqTagger_run1=b[0], SeqTagger_run2=b[1], difference_of_means=obs, welch_t=float(t), welch_p=float(p),
                     permutation_p=pp, assignments=n, assignments_more_extreme=more_extreme, smallest_possible_p=2 / n))
    v[f"{col}_diff_of_means"] = float(obs); v[f"{col}_welch_t"] = float(t); v[f"{col}_welch_p"] = float(p); v[f"{col}_perm_p"] = pp; v[f"{col}_more_extreme"] = more_extreme
v["assignments"] = n; v["perm_min_p"] = 2 / n
df = pd.DataFrame(rows); mm.write_table(df, "T97_run_level_tests"); print(df.round(3).to_string(index=False))
mm.register("test", v, "a14_run_level_tests.py")
