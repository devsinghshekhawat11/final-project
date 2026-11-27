"""Phase 3: exploratory correlates of the high-variation factors (authors' data only).

For the baseline factors with agreement <= 0.60 we test, within the authors' coded data, whether
implementation (partial or full) is associated with
  (a) the site's category (sector), (b) the site's rank (top 1,000 vs the rest),
  (c) the other high-variation factors (co-implementation).
All tests are exploratory: Fisher/chi-square p-values are uncorrected and n is small.
Outputs go to variation/.
"""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, fisher_exact

from baseline import config, load_baseline, per_factor_consistency
from baseline.factors import NAME

OUT = config.PROJECT_ROOT / "variation"


def cramers_v(t):
    if min(t.shape) < 2:
        return np.nan
    chi2 = chi2_contingency(t, correction=False)[0]
    return float(np.sqrt(chi2 / (t.values.sum() * (min(t.shape) - 1))))


def main():
    OUT.mkdir(exist_ok=True)
    v1 = load_baseline("V1")
    pf = per_factor_consistency(v1)
    hv = pf[pf.agreement <= 0.60].sort_values("agreement").factor.tolist()
    impl = v1[hv].apply(lambda s: s.map({0: np.nan, 1: 0, 2: 1, 3: 1}))
    big = v1.category.where(v1.category.isin(["Information Technology", "E-Commerce", "Finance",
                                               "Lifestyle & Leisure", "Authentication Provider"]), "Other")
    top = np.where(v1["rank"] <= 1000, "top-1000", "rank > 1000")
    rows, by_cat = [], []
    for f in hv:
        x = impl[f]
        m = x.notna()
        t_cat = pd.crosstab(big[m], x[m])
        t_rank = pd.crosstab(pd.Series(top)[m.to_numpy()].to_numpy(), x[m].to_numpy())
        p_cat = chi2_contingency(t_cat)[1] if min(t_cat.shape) > 1 else np.nan
        p_rank = fisher_exact(t_rank)[1] if t_rank.shape == (2, 2) else np.nan
        rate_top = x[m & (top == "top-1000")].mean() * 100
        rate_rest = x[m & (top != "top-1000")].mean() * 100
        rows.append({"factor": f, "name": NAME[f], "n_applicable": int(m.sum()), "implemented_pct": x[m].mean() * 100,
                     "cramers_v_category": cramers_v(t_cat), "p_category_chi2": p_cat,
                     "pct_top1000": rate_top, "pct_rank_gt_1000": rate_rest, "p_rank_fisher": p_rank})
        for c in sorted(big.unique()):
            sel = m & (big == c)
            by_cat.append({"factor": f, "category": c, "n": int(sel.sum()), "implemented_pct": x[sel].mean() * 100 if sel.any() else np.nan})
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "hv_factor_correlates.csv", index=False)
    pd.DataFrame(by_cat).pivot(index="factor", columns="category", values="implemented_pct").reindex(hv).to_csv(OUT / "hv_rate_by_category.csv")
    pd.DataFrame({"category": big.value_counts().index, "n_sites": big.value_counts().values}).to_csv(OUT / "category_sizes.csv", index=False)
    pair = []
    for a, b in itertools.combinations(hv, 2):
        m = impl[a].notna() & impl[b].notna()
        t = pd.crosstab(impl.loc[m, a], impl.loc[m, b])
        if t.shape == (2, 2):
            orr, p = fisher_exact(t)
            pair.append({"f1": a, "f2": b, "n": int(m.sum()), "both": int(t.loc[1, 1]), "neither": int(t.loc[0, 0]),
                         "only_f1": int(t.loc[1, 0]), "only_f2": int(t.loc[0, 1]),
                         "pct_agree": float((impl.loc[m, a] == impl.loc[m, b]).mean() * 100),
                         "phi": cramers_v(t) * (1 if t.loc[1, 1] * t.loc[0, 0] >= t.loc[1, 0] * t.loc[0, 1] else -1),
                         "odds_ratio": orr, "p_fisher": p})
    pr = pd.DataFrame(pair).sort_values("phi", ascending=False)
    pr.to_csv(OUT / "hv_pairwise_coimplementation.csv", index=False)
    # notification and re-authentication consistency across journey stages (V0 codes, applicable only)
    v0 = load_baseline("V0")
    def stage_pair(a, b, label):
        m = (v0[a] != 0) & (v0[b] != 0)
        ia, ib = v0.loc[m, a].isin([2, 3]), v0.loc[m, b].isin([2, 3])
        return {"pair": label, "n": int(m.sum()), "both": int((ia & ib).sum()), "neither": int((~ia & ~ib).sum()),
                f"only_{a}": int((ia & ~ib).sum()), f"only_{b}": int((~ia & ib).sum())}
    sp = pd.DataFrame([stage_pair("F14", "F27", "notify on setup (F14) vs on deletion (F27)"),
                       stage_pair("F14", "F16", "notify on setup (F14) vs on update (F16)"),
                       stage_pair("F13", "F26", "re-auth before setup (F13) vs before deletion (F26)")])
    sp.to_csv(OUT / "stage_consistency.csv", index=False)
    print("phase3_variation done:", ", ".join(hv))


if __name__ == "__main__":
    main()
