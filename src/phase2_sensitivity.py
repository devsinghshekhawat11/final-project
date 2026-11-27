"""Phase 2 / P4: baseline results and sensitivity analyses S1-S7.

Writes machine-readable results to baseline/work/ (read by phase2_assets.py and phase2_writeups.py).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from baseline import config
from baseline.data import derive, load_baseline, read_raw, rule_exception_cells
from baseline.metrics import (distance_summary, gower_matrix, implementation_rates, mean_distance_null,
                              mode_sensitivity, per_factor_consistency, rms_distance)
from baseline.validation import cluster_validation

N_BOOT = 500
N_PERM = 500
SELECTIVE = {"PayPal", "Target", "Best Buy", "Pixiv", "Shop", "Konami", "Sumup", "Money Forward", "Cash App", "Link",
             "Lnk", "Free Tax USA", "Webull", "Syncfusion", "Marshmallow", "Marketcircle", "Lowes", "Nintendo",
             "Binance", "OneLog"}
RMS = lambda X: rms_distance(X, "theoretical")  # noqa: E731
GOWER = lambda X: gower_matrix(X, "theoretical")  # noqa: E731


def fcols(df):
    return [c for c in df.columns if c.startswith("F")]


# ------------------------------------------------------------------------------------------- conditions
def v0_frame():
    return load_baseline("V0")


def s1b_frame():
    """Recode the 11 rule-exception cells to follow the stated rule, then derive V1.
    F20 := 2 where F10 = 1; F21 := 2 where F09 = 1. A 'partial' with the setup factor supported
    (Minter F20/F21, Crowdin F21) is set to 3: the rule reserves 'partial' for setup failures and the
    site does accept the authenticator at login. In V1 terms only the 4 setup-failing sites change (1 -> 3)."""
    v0 = load_baseline("V0").copy()
    for use, setup in (("F20", "F10"), ("F21", "F09")):
        v0.loc[(v0[setup] == 1), use] = 2
        v0.loc[(v0[setup] != 1) & (v0[use] == 2), use] = 3
    return derive(v0, "V1"), v0


def partial_merge(df, to):
    d = df.copy()
    for f in fcols(d):
        d.loc[d[f] == 2, f] = to
    return d


def conditions():
    v1 = load_baseline("V1")
    v0 = v0_frame()
    exc_sites = set(rule_exception_cells(read_raw())["site"])
    s1b, s1b_v0 = s1b_frame()
    out = {
        "S1a": dict(desc="Baseline: V1, rule-exception cells as coded, RMS/2", df=v1, v0=v0, metric="rms"),
        "S1b": dict(desc="Rule-exception cells recoded to follow the stated rule", df=s1b, v0=s1b_v0, metric="rms"),
        "S1c": dict(desc="The 6 rule-exception sites excluded (n = 105)", df=v1[~v1.site.isin(exc_sites)],
                    v0=v0[~v0.site.isin(exc_sites)], metric="rms"),
        "S2": dict(desc="LGTM and Tailscale excluded from every analysis (n = 109)", df=v1[v1.outlier_flag == 0],
                   v0=v0[v0.outlier_flag == 0], metric="rms"),
        "S3": dict(desc="Gower distance (theoretical ranges) instead of RMS", df=v1, v0=v0, metric="gower"),
        "S4-full": dict(desc="Partial matches merged into full (2 -> 3)", df=partial_merge(v1, 3), v0=v0, metric="rms"),
        "S4-non": dict(desc="Partial matches merged into non-match (2 -> 1)", df=partial_merge(v1, 1), v0=v0, metric="rms"),
        "S5-V0": dict(desc="Original 28 factors (V0)", df=v0, v0=v0, metric="rms"),
        "S5-merge": dict(desc="V1-merge-only: F09+F10 merged, F20/F21 as coded", df=load_baseline("V1-merge-only"),
                         v0=v0, metric="rms"),
        "S6-V2": dict(desc="V2: structural N/A coded as non-match", df=load_baseline("V2"), v0=v0, metric="rms"),
    }
    for c in out.values():
        c["df"] = c["df"].reset_index(drop=True)
        c["v0"] = c["v0"].reset_index(drop=True)
    return out


# ------------------------------------------------------------------------------------------- analysis
def run_condition(key, c, seed):
    df, metric = c["df"], c["metric"]
    fn = RMS if metric == "rms" else GOWER
    X = df[fcols(df)].to_numpy()
    names = df["site"].to_numpy()
    D = fn(X)
    st = distance_summary(D)
    rng = np.random.default_rng(seed)
    mnull = mean_distance_null(df[fcols(df)], fn, N_PERM, rng)
    cv_full = cluster_validation(D, n_boot=N_BOOT, n_perm=N_PERM, seed=seed + 1, data=X, dist_fn=fn)
    keep = ~np.isin(names, config.OUTLIER_SITES)
    if keep.all():
        cv_res, names_res = cv_full, names
    else:
        Xr = X[keep]
        cv_res = cluster_validation(fn(Xr), n_boot=N_BOOT, n_perm=N_PERM, seed=seed + 2, data=Xr, dist_fn=fn)
        names_res = names[keep]
    pf = per_factor_consistency(df)
    return dict(key=key, D=D, names=names, stats=st, mnull=mnull, cv_full=cv_full, cv_res=cv_res,
                names_res=names_res, pf=pf, v0=c["v0"])


def cv_row(key, scope, cv, names):
    pk = cv["per_k"].set_index("k")
    rows = []
    for k in sorted({3, cv["selected_k"]}):
        lab = cv["labels"][k]
        b = cv["bootstrap"][cv["bootstrap"].k == k]
        a = cv["ari"][cv["ari"].k == k].set_index("pair")["ari"]
        small = [", ".join(sorted(str(s).strip() for s in names[lab == cl])) for cl in sorted(set(lab))
                 if (lab == cl).sum() <= 5]
        rows.append({"condition": key, "scope": scope, "n_sites": len(names), "k": k,
                     "which": "paper k=3" if k == 3 else "data-selected k",
                     "selected_k_silhouette": cv["selected_k"], "selected_k_gap": cv["selected_k_gap"],
                     "sizes": sorted(pd.Series(lab).value_counts().tolist(), reverse=True),
                     "silhouette": float(pk.loc[k, "silhouette"]), "gap": float(pk.loc[k, "gap"]),
                     "cophenetic_average": float(cv["cophenetic"].set_index("linkage").loc["average", "cophenetic_r"]),
                     "ari_average_complete": float(a.get("average vs complete", np.nan)),
                     "ari_average_single": float(a.get("average vs single", np.nan)),
                     "ari_average_ward": float(a.get("average vs ward_on_mds", np.nan)),
                     "min_jaccard": float(b.mean_jaccard.min()), "jaccards": [round(x, 3) for x in b.mean_jaccard],
                     "p_at_k": float(pk.loc[k, "p_at_k"]), "p_max_over_k": cv["null"]["p_max_over_k"],
                     "small_clusters": " | ".join(small)})
    return rows


def judge(res, base, core, support):
    """Evaluate every headline conclusion for one condition. Returns {conclusion: (verdict, detail)}."""
    out = {}
    v0 = res["v0"]
    agree910 = (v0["F09"] == v0["F10"]).mean()
    out["C1"] = ("holds" if agree910 == 1 else "fails", f"F09=F10 on {int((v0['F09'] == v0['F10']).sum())}/{len(v0)}")
    rel = abs(res["mnull"]["rel_diff_pct"])
    out["C2"] = ("holds" if rel < 2 else "weakens" if rel < 5 else "fails",
                 f"obs {res['mnull']['observed']:.3f} vs null {res['mnull']['null_mean']:.3f} ({res['mnull']['rel_diff_pct']:+.2f}%)")
    cv = res["cv_full"]
    pk = cv["per_k"].set_index("k")
    a, b = cv["selected_k"] != 3, pk.loc[3, "silhouette"] < 0.25
    out["C3"] = ({2: "holds", 1: "weakens", 0: "fails"}[int(a) + int(b)],
                 f"selected k={cv['selected_k']}, sil(k=3)={pk.loc[3, 'silhouette']:.3f}")
    names = res["names"]
    if set(config.OUTLIER_SITES) <= set(names):
        avg = pd.Series(np.nansum(res["D"], 1) / (len(names) - 1), index=names).sort_values(ascending=False)
        top2 = set(avg.index[:2]) == set(config.OUTLIER_SITES)
        from baseline.validation import cut
        lab2 = cut(cv["linkage"], 2)
        small = names[lab2 == pd.Series(lab2).value_counts().idxmin()]
        split = set(small) == set(config.OUTLIER_SITES)
        out["C4"] = ({2: "holds", 1: "weakens", 0: "fails"}[int(top2) + int(split)],
                     f"top-2 mean distance: {top2}; k=2 isolates them: {split}")
    else:
        out["C4"] = ("n/a", "outliers excluded")
    # C5 / C6 on the residual sample
    r = res["cv_res"]
    rpk = r["per_k"].set_index("k")
    fails = {}
    for k in sorted({3, r["selected_k"]}):
        lab = r["labels"][k]
        bj = r["bootstrap"][r["bootstrap"].k == k].mean_jaccard
        ari = r["ari"][(r["ari"].k == k) & (r["ari"].pair == "average vs complete")].ari.iloc[0]
        crit = {"silhouette>=0.25": rpk.loc[k, "silhouette"] >= 0.25, "min Jaccard>=0.75": bj.min() >= 0.75,
                "null p<0.05": r["null"]["p_max_over_k"] < 0.05, "ARI(avg,complete)>=0.8": ari >= 0.8,
                "smallest cluster>=6": pd.Series(lab).value_counts().min() >= 6}
        fails[k] = [c for c, ok in crit.items() if not ok]
    ks = r["selected_k"]
    if any(len(v) == 0 for v in fails.values()):
        v5 = "fails"
    elif len(fails[ks]) == 1:
        v5 = "weakens"
    else:
        v5 = "holds"
    out["C5"] = (v5, "; ".join(f"k={k} fails {', '.join(v) or 'nothing'}" for k, v in fails.items()))
    lab = r["labels"][ks]
    bj = r["bootstrap"][r["bootstrap"].k == ks].set_index("cluster").mean_jaccard
    small_pass = [cl for cl in sorted(set(lab)) if (lab == cl).sum() <= 5 and bj.get(cl, 0) >= 0.75
                  and r["null"]["p_max_over_k"] < 0.05]
    members = [", ".join(sorted(str(s).strip() for s in res["names_res"][lab == cl])) for cl in small_pass]
    out["C6"] = ("fails" if small_pass else "holds",
                 ("passing small split: " + " | ".join(members)) if small_pass else
                 f"no cluster of <=5 sites passes (selected k={ks}, p={r['null']['p_max_over_k']:.3f})")
    # C7 paper Selective recovered at k=3?
    lab3 = cv["labels"][3]
    sel = SELECTIVE & set(names)
    best = max(len(sel & set(names[lab3 == cl])) / len(sel | set(names[lab3 == cl])) for cl in set(lab3))
    out["C7"] = ("fails" if best >= 0.75 else "holds", f"best Jaccard with paper Selective at k=3 = {best:.2f}")
    # C8 / C9 per-factor
    pf = res["pf"].set_index("factor")["agreement"]

    def look(f):
        if f in pf:
            return [pf[f]]
        if f == "F09_F10":
            return [pf[x] for x in ("F09", "F10") if x in pf]
        return []
    cv8 = [v for f in core for v in look(f)]
    m8 = min(cv8)
    out["C8"] = ("holds" if m8 >= 0.80 else "weakens" if m8 >= 0.70 else "fails", f"min agreement in core set = {m8:.3f}")
    cv9 = [v for f in support for v in look(f)]
    share = np.mean([v <= 0.65 for v in cv9])
    out["C9"] = ("holds" if share == 1 else "weakens" if share >= 0.75 else "fails",
                 f"{int(sum(v <= 0.65 for v in cv9))}/{len(cv9)} supporting factors at agreement <= 0.65 (max {max(cv9):.3f})")
    if res["key"] == "S3":
        out["C10"] = ("n/a", f"different scale (Gower mean {res['stats']['mean']:.3f})")
    else:
        d = res["stats"]["mean"] - base["mean"]
        out["C10"] = ("holds" if abs(d) <= 0.02 else "weakens" if abs(d) <= 0.05 else "fails",
                      f"mean {res['stats']['mean']:.3f} (baseline {base['mean']:.3f}, Δ {d:+.3f})")
    return out


CONCLUSIONS = {
    "C1": "F09 and F10 are coded identically for every site",
    "C2": "Mean pairwise distance is within 2% of its marginals-only (column-shuffle) expectation",
    "C3": "k = 3 is not supported: not the silhouette-selected k, and silhouette at k = 3 < 0.25",
    "C4": "LGTM and Tailscale are outliers (two most distant sites; isolated by the k = 2 split)",
    "C5": "No robust cluster structure among the remaining sites (no solution passes all five validation criteria)",
    "C6": "No small split (≤ 5 sites) passes validation among the remaining sites",
    "C7": "The paper's Selective cluster is not recovered at k = 3 (best Jaccard < 0.75)",
    "C8": "High current agreement (≥ 0.80) on every widely implemented factor (≥ 90% full match in the baseline)",
    "C9": "Supporting features split the sites: every factor with baseline agreement ≤ 0.60 stays ≤ 0.65",
    "C10": "Baseline mean distance (RMS/2) changes by at most 0.02",
}


def holm(p):
    p = np.asarray(p, float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, (m - rank) * p[i]))
        adj[i] = run
    return adj


def main():
    config.ensure_dirs()
    W = config.WORK_DIR
    conds = conditions()
    results = {}
    for i, (k, c) in enumerate(conds.items()):
        results[k] = run_condition(k, c, config.SEED + 100 * i)
        print(f"  sensitivity {k} done")
    base = results["S1a"]

    # ---- baseline outputs (S1a)
    v1 = load_baseline("V1")
    D_obs = rms_distance(v1, "observed_max")
    pd.DataFrame([{"scale": "RMS / 2 (baseline)", **base["stats"]},
                  {"scale": "RMS / observed max (paper scale)", **distance_summary(D_obs)}]).to_csv(W / "baseline_distance_summary.csv", index=False)
    v0 = load_baseline("V0")
    pd.DataFrame([{"scale": "RMS / observed max (paper, V0)", **distance_summary(rms_distance(v0, "observed_max"))},
                  {"scale": "RMS / 2 (V0)", **distance_summary(rms_distance(v0, "theoretical"))}]).to_csv(W / "v0_distance_summary.csv", index=False)
    ms = mode_sensitivity(base["D"]).assign(scale="RMS / 2")
    ms2 = mode_sensitivity(D_obs).assign(scale="RMS / observed max")
    pd.concat([ms, ms2]).to_csv(W / "baseline_mode_sensitivity.csv", index=False)
    base["pf"].to_csv(W / "baseline_per_factor.csv", index=False)
    implementation_rates(v1).to_csv(W / "baseline_implementation_rates.csv", index=False)
    implementation_rates(v0).to_csv(W / "v0_implementation_rates.csv", index=False)
    cvb = base["cv_full"]
    cvb["per_k"].to_csv(W / "baseline_cv_per_k.csv", index=False)
    cvb["cophenetic"].to_csv(W / "baseline_cv_cophenetic.csv", index=False)
    cvb["ari"].to_csv(W / "baseline_cv_ari.csv", index=False)
    cvb["bootstrap"].to_csv(W / "baseline_cv_bootstrap.csv", index=False)
    pd.DataFrame([cvb["null"]]).to_csv(W / "baseline_cv_null.csv", index=False)
    np.savetxt(W / "baseline_linkage_average.csv", cvb["linkage"], delimiter=",")
    base["cv_res"]["per_k"].to_csv(W / "baseline_residual_cv_per_k.csv", index=False)
    pd.DataFrame({"site": base["names"], "cluster_k3": cvb["labels"][3],
                  f"cluster_k{cvb['selected_k']}": cvb["labels"][cvb["selected_k"]]}).to_csv(W / "baseline_labels.csv", index=False)
    pd.DataFrame(base["D"], index=base["names"], columns=base["names"]).to_csv(W / "baseline_rms_theoretical_matrix.csv")
    f22 = v1["F22"]
    pd.DataFrame([{"denominator": "all sites", "n": len(f22), "non_match": int((f22 == 1).sum())},
                  {"denominator": "sites with an app (F22 applicable)", "n": int((f22 != 0).sum()),
                   "non_match": int((f22 == 1).sum())}]).assign(
        pct_half_up=lambda d: [((200 * a + b) // (2 * b)) for a, b in zip(d.non_match, d.n)],
        pct_exact=lambda d: d.non_match / d.n * 100).to_csv(W / "baseline_F22.csv", index=False)

    # ---- fixed sets for C8/C9 from the baseline
    pfb = base["pf"].set_index("factor")
    core = [f for f in pfb.index if pfb.loc[f, "full"] / pfb.loc[f, "n_applicable"] >= 0.90]
    support = [f for f in pfb.index if pfb.loc[f, "agreement"] <= 0.60]
    pd.DataFrame({"set": ["core (>=90% full match)"] * len(core) + ["supporting (agreement <= 0.60)"] * len(support),
                  "factor": core + support}).to_csv(W / "sens_factor_sets.csv", index=False)

    # ---- per-condition verdicts and summaries
    verdicts, metrics, cvrows = {}, [], []
    for k, r in results.items():
        verdicts[k] = judge(r, base["stats"], core, support)
        metrics.append({"condition": k, "description": conds[k]["desc"], "n_sites": len(r["names"]),
                        "n_factors": len(fcols(conds[k]["df"])), "metric": conds[k]["metric"],
                        **{f"dist_{x}": r["stats"][x] for x in ("mean", "median", "mode_exact", "max")},
                        "marg_null_mean": r["mnull"]["null_mean"], "marg_rel_diff_pct": r["mnull"]["rel_diff_pct"],
                        "marg_p": r["mnull"]["p_two_sided"]})
        cvrows += cv_row(k, "all sites", r["cv_full"], r["names"])
        if r["cv_res"] is not r["cv_full"]:
            cvrows += cv_row(k, "without LGTM/Tailscale", r["cv_res"], r["names_res"])
    pd.DataFrame(metrics).to_csv(W / "sens_metrics.csv", index=False)
    cvdf = pd.DataFrame(cvrows)
    cvdf.to_csv(W / "sens_cluster_validation.csv", index=False)

    # ---- S7 Holm across all p-values of Phase 1 and Phase 2
    P = []
    t3a = pd.read_csv(config.PROJECT_ROOT / "tables" / "t3a_observed_vs_null.csv")
    for _, r in t3a.iterrows():
        P.append({"phase": 1, "source": "tables/t3a_observed_vs_null.csv", "test": f"marginal null: {r.statistic}",
                  "p": r.p_two_sided, "n_perm": 1000})
    t4e = pd.read_csv(config.PROJECT_ROOT / "tables" / "t4e_permutation_null_silhouette.csv")
    for _, r in t4e.iterrows():
        P.append({"phase": 1, "source": "tables/t4e_permutation_null_silhouette.csv", "test": f"{r.combo}: {r.test}",
                  "p": r.p_one_sided, "n_perm": 500})
    for m in metrics:
        P.append({"phase": 2, "source": "work/sens_metrics.csv", "test": f"{m['condition']}: marginal null of mean distance",
                  "p": m["marg_p"], "n_perm": N_PERM})
    for _, r in cvdf.iterrows():
        P.append({"phase": 2, "source": "work/sens_cluster_validation.csv",
                  "test": f"{r.condition} ({r.scope}): silhouette null at k={r.k}", "p": r.p_at_k, "n_perm": N_PERM})
    seen = set()
    for _, r in cvdf.iterrows():
        key = (r.condition, r.scope)
        if key not in seen:
            seen.add(key)
            P.append({"phase": 2, "source": "work/sens_cluster_validation.csv",
                      "test": f"{r.condition} ({r.scope}): silhouette null maximised over k", "p": r.p_max_over_k,
                      "n_perm": N_PERM})
    P = pd.DataFrame(P)
    P["p_holm"] = holm(P.p)
    P["below_0.05_raw"] = P.p < 0.05
    P["below_0.05_holm"] = P.p_holm < 0.05
    P["min_attainable_p"] = 1 / (P.n_perm + 1)
    P.to_csv(W / "pvalues_holm.csv", index=False)

    # S7 verdicts: re-judge the p-dependent conclusions (C5, C6) for the baseline with Holm-adjusted p
    def holm_p(test):
        return float(P.loc[P.test == test, "p_holm"].iloc[0])
    s7 = {c: ("n/a", "no p-value involved") for c in CONCLUSIONS}
    hp = holm_p("S1a (without LGTM/Tailscale): silhouette null maximised over k")
    raw_p = base["cv_res"]["null"]["p_max_over_k"]
    v5, d5 = verdicts["S1a"]["C5"]
    s7["C5"] = ("holds" if (v5 == "holds" or hp >= 0.05) else v5, f"residual null p {raw_p:.3f} -> Holm {hp:.3f}")
    s7["C6"] = ("holds" if hp >= 0.05 else verdicts["S1a"]["C6"][0], f"residual null p {raw_p:.3f} -> Holm {hp:.3f}")
    hm = holm_p("S1a: marginal null of mean distance")
    s7["C2"] = (verdicts["S1a"]["C2"][0], f"effect-size criterion; departure p {base['mnull']['p_two_sided']:.3f} -> Holm {hm:.3f}")
    verdicts["S7"] = s7

    cols = list(conds) + ["S7"]
    mat = pd.DataFrame({c: [verdicts[c][k][0] for k in CONCLUSIONS] for c in cols}, index=list(CONCLUSIONS))
    det = pd.DataFrame({c: [verdicts[c][k][1] for k in CONCLUSIONS] for c in cols}, index=list(CONCLUSIONS))
    mat.insert(0, "conclusion", [CONCLUSIONS[k] for k in CONCLUSIONS])
    mat.index.name = det.index.name = "id"
    mat.to_csv(W / "sens_matrix.csv")
    det.to_csv(W / "sens_matrix_details.csv")
    pd.DataFrame([{"condition": k, "description": c["desc"]} for k, c in conds.items()] +
                 [{"condition": "S7", "description": "Holm correction across all Phase 1 and Phase 2 p-values"}]
                 ).to_csv(W / "sens_conditions.csv", index=False)
    print("phase2_sensitivity done")


if __name__ == "__main__":
    main()
