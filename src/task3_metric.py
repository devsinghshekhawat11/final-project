"""Task 3: what the consistency metric measures (H3, H4, H5) and per-factor consistency."""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import (FACTOR_IDS, ID2NAME, SEED, TAB, cut, gower_ordinal, hclust, load_raw, md_table,
                    paper_metric, rms_distance, savefig, site_list, summary_stats, upper, write_report)
from variants import DEL_GROUP, distance, metric_matrix, write_all

N_PERM = 1000


def permute_columns(A, rng):
    P = A.copy()
    for j in range(A.shape[1]):
        P[:, j] = A[rng.permutation(A.shape[0]), j]
    return P


def marginal_prediction(A):
    """Prediction of mean over pairs of the squared RMS distance from per-factor marginals only.
    E[(x_i - x_j)^2] over distinct applicable pairs = 2 * s^2 (ddof=1). Factors are weighted by the
    share of pairs where both sites are applicable. Exact when there is no N/A."""
    n = A.shape[0]
    num = den = 0.0
    per = []
    for j in range(A.shape[1]):
        x = A[:, j][A[:, j] != 0].astype(float)
        a = len(x)
        if a < 2:
            per.append((0.0, 0.0)); continue
        pi = a * (a - 1) / (n * (n - 1))
        term = 2 * x.var(ddof=1)
        per.append((pi, term))
        num += pi * term
        den += pi
    return num / den, per


def per_factor_consistency(X: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for f in X.columns:
        x = X[f]
        cnt = {k: int((x == k).sum()) for k in (0, 1, 2, 3)}
        a = cnt[1] + cnt[2] + cnt[3]
        agree = sum(c * (c - 1) for c in (cnt[1], cnt[2], cnt[3])) / (a * (a - 1)) if a > 1 else np.nan
        p = np.array([cnt[1], cnt[2], cnt[3]], float) / a
        p = p[p > 0]
        H = float(-(p * np.log(p)).sum() / np.log(3))
        rows.append({"factor": f, "name": ID2NAME.get(f, f), "full": cnt[3], "partial": cnt[2], "non": cnt[1],
                     "na": cnt[0], "n_applicable": a, "pair_agreement": agree, "norm_entropy": H,
                     "implemented_pct": (cnt[2] + cnt[3]) / a * 100 if a else np.nan})
    return pd.DataFrame(rows).sort_values(["pair_agreement", "norm_entropy"], ascending=[False, True])


def plot_consistency(pf: pd.DataFrame):
    pf = pf.iloc[::-1]
    fig, axes = plt.subplots(1, 2, figsize=(14, 9), sharey=True, gridspec_kw={"width_ratios": [1.1, 1]})
    y = np.arange(len(pf))
    lbl = [f"{f} {n}" for f, n in zip(pf.factor, pf.name)]
    axes[0].barh(y, pf.pair_agreement * 100, color="#4c72b0")
    axes[0].set_yticks(y, lbl, fontsize=8)
    axes[0].set_xlabel("Share of applicable site pairs with the same code (%)")
    axes[0].set_xlim(0, 100)
    axes[0].axvline(50, color="grey", lw=0.8, ls=":")
    for yi, h in zip(y, pf.norm_entropy):
        axes[0].text(101, yi, f"H={h:.2f}", va="center", fontsize=7)
    left = np.zeros(len(pf))
    for col, c in (("full", "#2a9d8f"), ("partial", "#e9c46a"), ("non", "#e76f51"), ("na", "#bbbbbb")):
        axes[1].barh(y, pf[col], left=left, color=c, label=col)
        left += pf[col].to_numpy()
    axes[1].set_xlabel("Number of sites (of 111)")
    axes[1].legend(loc="lower right", fontsize=8)
    fig.suptitle("Task 3b — Per-factor consistency (most consistent at top); H = normalised Shannon entropy over {non, partial, full}")
    fig.tight_layout()
    savefig(fig, "t3b_per_factor_consistency")


def main():
    df = load_raw()
    names = df["Websites"].to_numpy()
    V, _, changes = write_all(df)
    A0 = V["V0"].to_numpy()
    rng = np.random.default_rng(SEED)
    rep = ["# 03 — The consistency metric (H3, H4, H5)", ""]

    # ------------------------------------------------------------------ 3a
    Draw = rms_distance(A0)
    obs = {"normalised_mean": float(upper(Draw / np.nanmax(Draw)).mean()), "raw_mean": float(upper(Draw).mean()),
           "raw_mean_sq": float(upper(Draw ** 2).mean()), "max": float(np.nanmax(Draw))}
    perm = []
    for _ in range(N_PERM):
        P = permute_columns(A0, rng)
        Dp = rms_distance(P)
        u = upper(Dp)
        perm.append({"normalised_mean": u.mean() / np.nanmax(Dp), "raw_mean": u.mean(),
                     "raw_mean_sq": (u ** 2).mean(), "max": np.nanmax(Dp)})
    perm = pd.DataFrame(perm)
    perm.to_csv(TAB / "t3a_permutation_null.csv", index=False)
    pred_sq, per_terms = marginal_prediction(A0)
    # exact identity check on factors with no N/A
    full_cols = [j for j in range(28) if (A0[:, j] != 0).all()]
    Af = A0[:, full_cols]
    Df = rms_distance(Af)
    lhs = upper(Df ** 2).mean()
    rhs = np.mean([2 * Af[:, j].astype(float).var(ddof=1) for j in range(Af.shape[1])])
    rows3a = []
    for k in ("normalised_mean", "raw_mean", "raw_mean_sq", "max"):
        q = perm[k]
        rows3a.append({"statistic": k, "observed": obs[k], "null_mean": q.mean(), "null_sd": q.std(ddof=1),
                       "null_2.5%": q.quantile(0.025), "null_97.5%": q.quantile(0.975),
                       "z": (obs[k] - q.mean()) / q.std(ddof=1),
                       "p_two_sided": (np.sum(np.abs(q - q.mean()) >= abs(obs[k] - q.mean())) + 1) / (N_PERM + 1),
                       "observed_minus_null_pct": (obs[k] - q.mean()) / q.mean() * 100})
    t3a = pd.DataFrame(rows3a)
    t3a.to_csv(TAB / "t3a_observed_vs_null.csv", index=False)
    contrib = pd.DataFrame({"factor": FACTOR_IDS, "pair_share_pi": [p for p, _ in per_terms],
                            "two_var": [t for _, t in per_terms]})
    contrib["share_of_predicted_mean_sq_%"] = contrib.pair_share_pi * contrib.two_var / (contrib.pair_share_pi * contrib.two_var).sum() * 100
    contrib.sort_values("share_of_predicted_mean_sq_%", ascending=False).to_csv(TAB / "t3a_factor_contributions.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    for ax, k, t in ((axes[0], "normalised_mean", "Mean pairwise distance (paper metric, max-normalised)"),
                     (axes[1], "raw_mean_sq", "Mean pairwise squared RMS distance (un-normalised)")):
        ax.hist(perm[k], bins=40, color="#999999", edgecolor="white", label=f"{N_PERM} column-wise permutations")
        ax.axvline(obs[k], color="#d62728", lw=2, label=f"observed = {obs[k]:.3f}")
        if k == "raw_mean_sq":
            ax.axvline(pred_sq, color="#1f77b4", lw=2, ls="--", label=f"marginal prediction = {pred_sq:.3f}")
        ax.set_title(t, fontsize=10)
        ax.legend(fontsize=8)
    fig.suptitle("Task 3a — H3: does the mean distance depend only on factor marginals?")
    fig.tight_layout()
    savefig(fig, "t3a_permutation_null_mean_distance")
    rep += ["## 3a. H3 — mean distance vs a marginals-only null", "",
            f"Each factor column was shuffled independently across sites ({N_PERM} times, seed {SEED}); this keeps "
            "every factor's distribution (including its N/A count) but destroys between-factor structure.", "",
            md_table(t3a, floatfmt="{:.4f}"), "",
            f"**Analytic marginal prediction** of the mean squared RMS distance: Σ_f π_f·2s²_f / Σ_f π_f = "
            f"**{pred_sq:.4f}** (π_f = share of pairs where f is applicable to both; s²_f = variance of the "
            f"factor's codes). Observed: **{obs['raw_mean_sq']:.4f}**; permutation mean: "
            f"**{perm.raw_mean_sq.mean():.4f}**.", "",
            f"Exact-identity check on the {len(full_cols)} factors with no N/A: mean over pairs of the squared RMS "
            f"distance = {lhs:.6f}; (1/p)·Σ 2s²_f = {rhs:.6f} (difference {abs(lhs - rhs):.1e}). The mean "
            "squared distance is exactly a function of the per-factor variances.", "",
            "Per-factor contributions to the predicted mean: `tables/t3a_factor_contributions.csv`. "
            "Figure: `figures/t3a_permutation_null_mean_distance.png`.", ""]

    # ------------------------------------------------------------------ 3b
    pf = per_factor_consistency(V["V0"])
    pf.to_csv(TAB / "t3b_per_factor_consistency.csv", index=False)
    plot_consistency(pf)
    rep += ["## 3b. Per-factor consistency (V0), most to least consistent", "",
            "`pair_agreement` = share of applicable site pairs with the same code (Σ n_k(n_k−1) / a(a−1)); "
            "`norm_entropy` = Shannon entropy over {1,2,3} / log 3. Figure: `figures/t3b_per_factor_consistency.png`.", "",
            md_table(pf, floatfmt="{:.3f}"), ""]

    # ------------------------------------------------------------------ 3c
    ch = pd.DataFrame(changes, columns=["site", "factor", "old", "new", "rule"])
    by_rule = ch.groupby("rule").agg(cells=("site", "size"), sites=("site", lambda s: site_list(sorted(set(s)))))
    rep += ["## 3c. Structural N/A recode (V2, V2-alt)", "",
            f"V2 = V1 + recodes. Cells changed: **{len(ch)}** across **{ch.site.nunique()}** sites "
            "(full list: `data/derived/V2_recoded_cells.csv`).", "", md_table(by_rule, index=True), "",
            "Genuine N/A kept: F07, F11 (no passwords / no SMS-OTP), F22 (no app). After the recodes, remaining N/A "
            "by column in V2: " + str({c: int(v) for c, v in (V['V2'] == 0).sum().items() if v}) + ".", "",
            "V2-alt: F24–F28 replaced by DEL_LEVEL = number of F24–F28 coded partial or full (0–5). Distribution: "
            + str(V["V2-alt"]["DEL_LEVEL"].value_counts().sort_index().to_dict()) + ".", ""]

    # H4 site-level test: do the weakest sites (no management UI or no delete option) look closer to
    # everyone else when their structurally-missing factors are dropped (V1) than when coded as non-match (V2)?
    weak = list(V["V0"].index[(V["V0"]["F23"] == 1) | (V["V0"]["F24"] == 1)])
    recoded = list(dict.fromkeys(ch.site))  # all 61 sites touched by the V2 recode
    h4 = []
    for metric in ("gower", "rms_abs"):
        for vk in ("V1", "V2"):
            if metric == "gower":
                Dm = distance(V[vk], "gower")
            else:
                from common import rms_distance_float
                Dm = rms_distance_float(metric_matrix(V[vk], "paper")[0]) / 2
            avg = (Dm.sum(1) / (len(Dm) - 1))
            rank = pd.Series(avg, index=V[vk].index).rank(ascending=False)
            for s_ in recoded:
                i = list(V[vk].index).index(s_)
                h4.append({"site": s_.strip(), "weakest_F23_or_F24_fail": s_ in weak, "metric": metric, "variant": vk,
                           "mean_dist_to_others": avg[i], "rank_most_distant_of_111": int(rank[s_])})
    h4 = pd.DataFrame(h4)
    h4w = h4.pivot_table(index=["site", "weakest_F23_or_F24_fail"], columns=["metric", "variant"], values="mean_dist_to_others")
    h4w.columns = [f"{m}_{v}" for m, v in h4w.columns]
    h4r = h4.pivot_table(index=["site", "weakest_F23_or_F24_fail"], columns=["metric", "variant"], values="rank_most_distant_of_111")
    h4r.columns = [f"rank_{m}_{v}" for m, v in h4r.columns]
    h4t = h4w.join(h4r).reset_index()
    h4t["gower_change"] = h4t.gower_V2 - h4t.gower_V1
    h4t.to_csv(TAB / "t3c_H4_recoded_sites.csv", index=False)
    wk = h4t[h4t.weakest_F23_or_F24_fail]
    rest = h4t[~h4t.weakest_F23_or_F24_fail]
    from sklearn.metrics import adjusted_rand_score
    ari12 = {m: adjusted_rand_score(cut(hclust(distance(V["V1"], m)), 3), cut(hclust(distance(V["V2"], m)), 3)) for m in ("paper", "gower")}
    f25 = (V["V0"]["F25"] == 1).sum() / (V["V0"]["F25"] != 0).sum() * 100
    f26 = (V["V0"]["F26"] == 1).sum() / (V["V0"]["F26"] != 0).sum() * 100
    f16 = (V["V0"]["F16"] == 1).sum() / (V["V0"]["F16"] != 0).sum() * 100
    rep += [f"### H4 site-level check (all {len(h4t)} recoded sites)", "",
            "Mean distance to the other 110 sites when structurally-missing factors are dropped (V1) vs coded "
            "non-match (V2); rank 1 = most distant. Absolute-scale metrics only. Full table: "
            "`tables/t3c_H4_recoded_sites.csv`.", "",
            f"**The 8 weakest sites (F23 or F24 = non-match):**", "",
            md_table(wk.drop(columns=["weakest_F23_or_F24_fail"]), floatfmt="{:.4f}"), "",
            f"- Weakest 8: Gower distance to others rises for {int((wk.gower_change > 0).sum())}/8 "
            f"(median change {wk.gower_change.median():+.4f}).",
            f"- Other {len(rest)} recoded sites (almost all: F16 N/A→1 because F15 = non-match): rises for "
            f"{int((rest.gower_change > 0).sum())}/{len(rest)} (median change {rest.gower_change.median():+.4f}).",
            f"- Mechanism: among applicable sites the recoded factors are mostly non-match already (F25 {f25:.0f}%, "
            f"F26 {f26:.0f}%, F16 {f16:.0f}% non-match), so adding a non-match cell adds agreement with most sites "
            "rather than disagreement. Recoding a factor where most applicable sites are full (e.g. F27, 69% implemented) does push a site away; this is the likely reason Papermark moves away (not separately decomposed).",
            f"- k=3 average-linkage partition V1 vs V2: ARI = {ari12['paper']:.3f} (paper metric), {ari12['gower']:.3f} (Gower).", ""]

    # ------------------------------------------------------------------ 3d / 3f
    rows = []
    Ds = {}
    for vk in ("V0", "V1", "V1b", "V2", "V2-alt"):
        for mk in ("paper", "rms_abs", "gower"):
            if mk == "rms_abs":
                A, _ = metric_matrix(V[vk], "paper")
                from common import rms_distance_float
                D = rms_distance_float(A) / 2.0  # absolute scale: max possible RMS on 1..3 codes is 2
            else:
                D = distance(V[vk], mk)
            Ds[(vk, mk)] = D
            st = summary_stats(D)
            lab = cut(hclust(D, "average"), 3)
            sz = sorted(pd.Series(lab).value_counts().tolist(), reverse=True)
            rows.append({"variant": vk, "metric": mk, "mean": st["mean"], "median": st["median"],
                         "mode_exact": st["mode_exact"], "mode_round2": st["mode_r2"], "max": st["max"],
                         "k3_average_sizes": sz, "largest_cluster_share_%": sz[0] / 111 * 100})
    head = pd.DataFrame(rows)
    head.to_csv(TAB / "t3f_headline_numbers.csv", index=False)
    for (vk, mk), D in Ds.items():
        if mk == "gower":
            pd.DataFrame(D, index=names, columns=names).to_csv(TAB / f"t3d_gower_{vk}.csv")

    # ------------------------------------------------------------------ 3e
    D = paper_metric(A0)
    mx = np.nanmax(Draw)
    iu = np.argwhere(np.triu(np.isclose(Draw, mx), 1))
    maxpairs = [(names[i].strip(), names[j].strip()) for i, j in iu]
    keep = ~np.isin(names, ["LGTM", "Tailscale"])
    Dsub_raw = Draw[np.ix_(keep, keep)]
    Dsub = Dsub_raw / np.nanmax(Dsub_raw)
    G0 = Ds[("V0", "gower")]
    G2 = Ds[("V2", "gower")]
    rows_e = []
    iu109 = np.argwhere(np.triu(np.isclose(Dsub_raw, np.nanmax(Dsub_raw)), 1))
    n109 = names[keep]
    maxpairs109 = [(n109[i].strip(), n109[j].strip()) for i, j in iu109]
    for lab_, M in (("paper metric, all 111", D),
                    ("paper metric, 109, NOT re-normalised (still ÷ 111-site max)", Dsub_raw / mx),
                    ("paper metric, 109 (drop LGTM, Tailscale), re-normalised", Dsub),
                    ("Gower V0, all 111", G0), ("Gower V0, 109", G0[np.ix_(keep, keep)]),
                    ("Gower V2, all 111", G2), ("Gower V2, 109", G2[np.ix_(keep, keep)])):
        u = upper(M)
        rows_e.append({"matrix": lab_, "mean": u.mean(), "median": np.median(u), "max": u.max()})
    # leave-one-site-out sensitivity of the max-normalised mean
    loo = []
    for i in range(len(names)):
        k = np.arange(len(names)) != i
        sub = Draw[np.ix_(k, k)]
        loo.append(upper(sub / np.nanmax(sub)).mean())
    loo = np.array(loo)
    t3e = pd.DataFrame(rows_e)
    t3e.to_csv(TAB / "t3e_max_anchor.csv", index=False)
    # how many sites take part in a pair at the maximum
    who = pd.Series([s for p in maxpairs for s in p]).value_counts()
    rep += ["## 3d. Gower distance", "",
            "Gower for ordinal codes: mean over co-applicable factors of |x−y|/range, with range = the coding "
            "scale's theoretical range (2 for 1–3; 5 for DEL_LEVEL), so the scale is absolute (0 = identical on "
            "every co-applicable factor, 1 = opposite extremes on all). No division by the observed max. "
            "Matrices: `tables/t3d_gower_*.csv`. Summary in 3f.", "",
            "## 3e. H5 — what anchors the max", "",
            f"Raw RMS maximum = {mx:.4f} (theoretical max 2). It is attained by **{len(maxpairs)} pair(s)**: "
            f"{maxpairs}. Sites appearing in max pairs: {who.to_dict()}.", "",
            md_table(t3e, floatfmt="{:.4f}"), "",
            f"Decomposition: dropping the two sites alone moves the mean {upper(D).mean():.4f} → {upper(Dsub_raw / mx).mean():.4f}; "
            f"re-normalising to the new maximum ({np.nanmax(Dsub_raw):.4f}, set by {maxpairs109}) moves it on to "
            f"{upper(Dsub).mean():.4f}.", "",
            f"Leave-one-site-out (re-normalising each time): the paper-metric mean ranges "
            f"{loo.min():.4f}–{loo.max():.4f}; removing {names[loo.argmax()].strip()} moves it most.", "",
            "## 3f. Headline numbers by variant × metric", "",
            "`paper` = RMS / observed max (paper); `rms_abs` = RMS / 2 (same metric on an absolute scale); "
            "`gower` = Gower (absolute). k=3 average-linkage sizes in each case.", "",
            md_table(head, floatfmt="{:.4f}"), ""]
    f22 = V["V0"]["F22"]
    n_fail, n_app = int((f22 == 1).sum()), int((f22 != 0).sum())
    rep += [f"**F22 (Mobile-App-Usage) failures:** {n_fail} non-matches = **{n_fail / 111 * 100:.1f}% of all 111 sites** "
            f"(the paper's '21%'), but **{n_fail / n_app * 100:.1f}% of the {n_app} sites that have an app**. The "
            f"remaining {111 - n_app} sites have no app (N/A).", ""]
    pd.DataFrame([{"denominator": "all 111 sites", "failures": n_fail, "pct": n_fail / 111 * 100},
                  {"denominator": f"sites with an app ({n_app})", "failures": n_fail, "pct": n_fail / n_app * 100}]
                 ).to_csv(TAB / "t3f_F22_denominator.csv", index=False)
    rep.append("## Interpretation (analyst notes)\n\nSee `FINDINGS.md` for the H3–H5 verdicts.")
    write_report("03_metric.md", "\n".join(rep))
    print("task3 done")


if __name__ == "__main__":
    main()
