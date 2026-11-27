"""Task 2: factor redundancy and rule-derived coding (H1, H2)."""
from __future__ import annotations

import itertools

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, spearmanr
from sklearn.metrics import adjusted_rand_score, cohen_kappa_score
from sklearn.model_selection import LeaveOneOut, cross_val_score
from sklearn.tree import DecisionTreeClassifier, export_text

from common import (FACTOR_IDS, ID2NAME, PAPER_CLUSTER_NAMES, SEED, TAB, cut, hclust, load_raw, md_table,
                    savefig, site_list, write_report)
from variants import distance, write_all


def cramers_v(a, b):
    t = pd.crosstab(a, b)
    if t.shape[0] < 2 or t.shape[1] < 2:
        return np.nan
    chi2 = chi2_contingency(t, correction=False)[0]
    return float(np.sqrt(chi2 / (t.values.sum() * (min(t.shape) - 1))))


def agreement_matrix(X: pd.DataFrame):
    rows = []
    for f, g in itertools.combinations(X.columns, 2):
        m = (X[f] != 0) & (X[g] != 0)
        a, b = X.loc[m, f], X.loc[m, g]
        n = int(m.sum())
        rho = spearmanr(a, b).statistic if a.nunique() > 1 and b.nunique() > 1 else np.nan
        kap = cohen_kappa_score(a, b, labels=[1, 2, 3]) if n else np.nan
        rows.append({"f1": f, "f2": g, "n_both_applicable": n, "pct_agreement": float((a == b).mean() * 100),
                     "spearman": float(rho), "cramers_v": cramers_v(a, b), "cohen_kappa": float(kap)})
    return pd.DataFrame(rows)


def square(pairs, col, ids):
    M = pd.DataFrame(np.nan, index=ids, columns=ids)
    for _, r in pairs.iterrows():
        M.loc[r.f1, r.f2] = M.loc[r.f2, r.f1] = r[col]
    return M


def plot_heatmaps(pairs, ids):
    fig, axes = plt.subplots(1, 3, figsize=(24, 8))
    specs = [("pct_agreement", "Percent agreement (both applicable)", 0, 100, "viridis"),
             ("spearman", "Spearman correlation", -1, 1, "RdBu_r"),
             ("cramers_v", "Cramér's V", 0, 1, "viridis")]
    for ax, (col, title, lo, hi, cmap) in zip(axes, specs):
        M = square(pairs, col, ids).to_numpy(dtype=float, copy=True)
        np.fill_diagonal(M, hi if col != "spearman" else 1)
        im = ax.imshow(M, vmin=lo, vmax=hi, cmap=cmap)
        ax.set_xticks(range(len(ids)), ids, rotation=90, fontsize=7)
        ax.set_yticks(range(len(ids)), ids, fontsize=7)
        ax.set_title(title)
        fig.colorbar(im, ax=ax, fraction=0.046)
    fig.suptitle("Task 2a — Pairwise factor agreement, 28 factors x 111 sites (N/A cells excluded pairwise)")
    savefig(fig, "t2a_factor_agreement_heatmaps")


def cluster_compare(D, ref_labels, names, k=3):
    lab = cut(hclust(D, "average"), k)
    ari = adjusted_rand_score(ref_labels, lab)
    sizes = pd.Series(lab).value_counts().sort_values(ascending=False)
    sel = set(names[ref_labels == 2])
    best = max(((len(sel & set(names[lab == c])) / len(sel | set(names[lab == c])), c) for c in sizes.index))
    ct = pd.crosstab(pd.Series(ref_labels, name="paper").map(PAPER_CLUSTER_NAMES), pd.Series(lab, name="new"))
    return lab, ari, sizes.tolist(), best, ct


def main():
    df = load_raw()
    names = df["Websites"].to_numpy()
    paper = df["Cluster"].to_numpy()
    V, vlog, _ = write_all(df)
    X = V["V0"]
    rep = ["# 02 — Factor redundancy and rule-derived coding (H1, H2)", ""]

    # 2a
    pairs = agreement_matrix(X)
    pairs.to_csv(TAB / "t2a_factor_pair_agreement.csv", index=False)
    plot_heatmaps(pairs, FACTOR_IDS)
    hi = pairs[pairs.pct_agreement >= 95].sort_values("pct_agreement", ascending=False)
    rep += ["## 2a. Pairwise agreement", "",
            "For every factor pair, on sites where both are applicable: percent agreement, Spearman ρ, "
            "Cramér's V, and Cohen's κ (added because raw agreement is inflated when both factors are "
            "near-constant). Figure: `figures/t2a_factor_agreement_heatmaps.png`.", "",
            f"Pairs with agreement ≥ 95% ({len(hi)}):", "", md_table(hi), "",
            "Top 10 pairs by Cramér's V:", "",
            md_table(pairs.sort_values("cramers_v", ascending=False).head(10)), ""]

    # 2b
    ct910 = pd.crosstab(X["F09"], X["F10"], margins=True)
    agree910 = int((X["F09"] == X["F10"]).sum())
    rep += ["## 2b. F09 (HSK-Setup) vs F10 (Cross-Device-Setup)", "",
            md_table(ct910, index=True), "",
            f"Agreement: **{agree910}/111** sites. Paper cluster x F09: "
            + str(pd.crosstab(pd.Series(paper).map(PAPER_CLUSTER_NAMES), X["F09"].to_numpy()).to_dict()), ""]

    # 2c
    out2c = []
    for use, setup in (("F20", "F10"), ("F21", "F09")):
        ct = pd.crosstab(X[use].rename(f"{use} ({ID2NAME[use]})"), X[setup].rename(f"{setup} ({ID2NAME[setup]})"))
        part = X[use] == 2
        expl = part & (X[setup] == 1)
        unexpl = part & (X[setup] != 1)
        viol = (X[setup] == 1) & (X[use] != 2)
        out2c += [f"### {use} vs {setup}", "", md_table(ct, index=True), "",
                  f"- {use} partials: {int(part.sum())}; coinciding with {setup} non-match: **{int(expl.sum())}**.",
                  f"- Partials NOT explained by the rule ({setup} ≠ non-match): {int(unexpl.sum())} — "
                  f"{site_list(X.index[unexpl])}.",
                  f"- {setup} non-match but {use} not coded partial (rule not applied): {int(viol.sum())} — "
                  + ", ".join(f"{s.strip()} ({use}={X.loc[s, use]})" for s in X.index[viol]) + ".", ""]
    both = pd.crosstab([X["F09"], X["F10"]], [X["F20"], X["F21"]])
    rep += ["## 2c. Rule-derived partials", ""] + out2c + [
        "Joint table (rows F09,F10; columns F20,F21):", "", md_table(both, index=True), ""]

    # 2d/2e
    V["V1c"] = V["V1"].drop(columns=["F09+F10", "F20", "F21"])
    vlog.append("V1c (extra diagnostic, not requested): V1 with the merged F09+F10 AND F20, F21 removed, "
                "i.e. no roaming-authenticator information at all.")
    res = []
    cts = []
    for k in ("V0", "V1", "V1b", "V1c"):
        D = distance(V[k], "paper")
        lab, ari, sizes, best, ct = cluster_compare(D, paper, names)
        moved = names[(pd.Series(lab).map(ct.loc[:, :].idxmax(axis=0).to_dict()) .to_numpy()
                       != pd.Series(paper).map(PAPER_CLUSTER_NAMES).to_numpy())]
        res.append({"variant": k, "n_factors": V[k].shape[1], "sizes_k3": sizes, "ARI_vs_paper": ari,
                    "best_jaccard_with_Selective": best[0], "n_sites_relabelled": len(moved),
                    "relabelled_sites": site_list(moved)})
        cts += [f"**{k}** — paper cluster (rows) × new k=3 cluster (cols):", "", md_table(ct, index=True), ""]
    res = pd.DataFrame(res)
    res.to_csv(TAB / "t2e_variant_clustering.csv", index=False)
    rep += ["## 2d. Variants", ""] + [f"- {l}" for l in vlog] + [
        "- V1b: V1 with F20 and F21 removed.", "",
        "## 2e. Paper metric + average linkage + k=3 on each variant", "", md_table(res), ""] + cts

    # 2f decision trees
    y = pd.Series(paper).map(PAPER_CLUSTER_NAMES).to_numpy()
    trees = []
    txt = []
    for d in (1, 2, 3):
        clf = DecisionTreeClassifier(max_depth=d, random_state=SEED).fit(X.to_numpy(), y)
        acc = clf.score(X.to_numpy(), y)
        loo = cross_val_score(DecisionTreeClassifier(max_depth=d, random_state=SEED), X.to_numpy(), y,
                              cv=LeaveOneOut()).mean()
        trees.append({"max_depth": d, "train_accuracy": acc, "LOO_accuracy": loo,
                      "n_misclassified_train": int(round((1 - acc) * len(y)))})
        txt += [f"Depth {d}:", "```", export_text(clf, feature_names=list(X.columns)), "```", ""]
    trees = pd.DataFrame(trees)
    trees.to_csv(TAB / "t2f_decision_trees.csv", index=False)
    two = y != "Experimental"
    rule = np.where(X["F09"].to_numpy() == 1, "Selective", "Standard")
    rule_acc = (rule[two] == y[two]).mean()
    rule10 = np.where(X["F10"].to_numpy() == 1, "Selective", "Standard")
    rep += ["## 2f. Decision trees predicting the paper's labels from the 28 factors", "",
            md_table(trees), "", *txt,
            f"**One-rule check (Standard vs Selective, n=109):** 'F09 = non-match → Selective' reproduces the "
            f"split for {int((rule[two] == y[two]).sum())}/109 sites (accuracy {rule_acc:.3f}); the same rule on F10: "
            f"{int((rule10[two] == y[two]).sum())}/109. F09 and F10 are identical columns, so the tree's choice "
            "between them is a tie broken by column order.", ""]
    rep.append(INTERP)
    write_report("02_redundancy.md", "\n".join(rep))
    print("task2 done")


INTERP = """## Interpretation (analyst notes)

See `FINDINGS.md` for the verdicts on H1 and H2.
"""

if __name__ == "__main__":
    main()
