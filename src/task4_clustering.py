"""Task 4: validate the clustering (H6)."""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import cophenet, dendrogram, to_tree
from scipy.spatial.distance import squareform
from sklearn.metrics import adjusted_rand_score, silhouette_score

from common import (FACTOR_IDS, ID2NAME, SEED, TAB, cut, hclust, load_raw, md_table, relabel_by_size,
                    savefig, site_list, upper, ward_on_mds, write_report)
from variants import distance, write_all

OUTLIERS = ["LGTM", "Tailscale"]
# (metric, variant, drop_outliers). The 109-site runs remove LGTM/Tailscale, whose isolation dominates
# silhouette and the permutation null on the full sample.
COMBOS = [("paper", "V0", False), ("gower", "V2", False), ("gower", "V0", False), ("paper", "V2", False),
          ("paper", "V0", True), ("gower", "V2", True), ("paper", "V1", True)]


def ctag(mk, vk, sub):
    return f"{mk}/{vk}" + ("/109" if sub else "")
KS = range(2, 11)
N_BOOT = 500
N_NULL = 500
GROUPS = {"LinkedIn": ["LinkedIn"], "Turnkey+SK Telecom+Techbookfest": ["Turnkey", "SK Telecom", "Techbookfest"],
          "Binance+OneLog": ["Binance", "OneLog"], "LGTM+Tailscale": ["LGTM", "Tailscale"]}


def sil(D, lab):
    if len(set(lab)) < 2 or len(set(lab)) >= len(lab):
        return np.nan
    return float(silhouette_score(D, lab, metric="precomputed"))


def linkages(D):
    out = {m: hclust(D, m) for m in ("average", "complete", "single")}
    Zw, _, neg = ward_on_mds(D)
    out["ward(MDS)"] = Zw
    return out, neg


def gaps(Z, n):
    h = Z[:, 2]
    rows = []
    for k in KS:
        upper_h = h[n - k]        # merge that would take k clusters -> k-1
        lower_h = h[n - k - 1]    # merge that created the k-cluster partition
        rows.append({"k": k, "cut_low": lower_h, "cut_high": upper_h, "gap": upper_h - lower_h})
    return pd.DataFrame(rows)


def jaccard_boot(D, k, base, rng, n_boot=N_BOOT):
    n = len(base)
    clusters = sorted(set(base))
    J = {c: [] for c in clusters}
    for _ in range(n_boot):
        idx = rng.choice(n, n, replace=True)
        Zb = hclust(D[np.ix_(idx, idx)], "average")
        lb = cut(Zb, k)
        site_lab = {}
        for i, l in zip(idx, lb):
            site_lab.setdefault(i, l)
        uniq = np.array(sorted(site_lab))
        bl = np.array([site_lab[i] for i in uniq])
        for c in clusters:
            C = set(uniq[base[uniq] == c])
            if not C:
                continue
            J[c].append(max(len(C & set(uniq[bl == b])) / len(C | set(uniq[bl == b])) for b in set(bl)))
    return {c: (float(np.mean(v)), len(v)) for c, v in J.items()}


def permute_columns(X, rng):
    P = X.copy()
    for c in P.columns:
        P[c] = P[c].to_numpy()[rng.permutation(len(P))]
    return P


def tree_info(Z, names):
    root, nodes = to_tree(Z, rd=True)
    parent = {}
    for nd in nodes:
        if not nd.is_leaf():
            parent[nd.left.id] = nd
            parent[nd.right.id] = nd
    leaves = {nd.id: set(nd.pre_order()) for nd in nodes}
    name_ix = {str(n).strip(): i for i, n in enumerate(names)}
    rows = []
    for g, members in GROUPS.items():
        if not all(m in name_ix for m in members):
            continue
        ids = {name_ix[m] for m in members}
        cand = [nd for nd in nodes if ids <= leaves[nd.id]]
        node = min(cand, key=lambda nd: nd.count)
        par = parent.get(node.id)
        sib = (par.right if par.left.id == node.id else par.left) if par else None
        rows.append({"group": g, "smallest_subtree_size": node.count,
                     "subtree_members": site_list(names[sorted(leaves[node.id])]) if node.count <= 8 else f"{node.count} sites",
                     "formed_at_height": node.dist, "joins_rest_at_height": par.dist if par else np.nan,
                     "joins_branch_of_size": sib.count if sib else np.nan})
    top = []
    for r in Z[::-1][:8]:
        a, b = int(r[0]), int(r[1])
        top.append({"height": r[2], "size_a": nodes[a].count, "size_b": nodes[b].count,
                    "smaller_side": site_list(names[sorted(leaves[a] if nodes[a].count <= nodes[b].count else leaves[b])])
                    if min(nodes[a].count, nodes[b].count) <= 6 else f"{min(nodes[a].count, nodes[b].count)} sites"})
    return pd.DataFrame(rows), pd.DataFrame(top)


def outliers(D, lab, names):
    rows = []
    for c in sorted(set(lab)):
        idx = np.where(lab == c)[0]
        if len(idx) < 3:
            rows.append({"cluster": c, "site": site_list(names[idx]), "avg_dist_own": np.nan, "p95": np.nan,
                         "note": f"cluster of size {len(idx)}"})
            continue
        sub = D[np.ix_(idx, idx)]
        avg = sub.sum(1) / (len(idx) - 1)
        p95 = np.percentile(avg, 95)
        for i, a in zip(idx, avg):
            if a > p95:
                rows.append({"cluster": c, "site": str(names[i]).strip(), "avg_dist_own": a, "p95": p95, "note": ""})
    return pd.DataFrame(rows)


def profile(X0: pd.DataFrame, lab):
    rows = []
    for c in sorted(set(lab)):
        g = X0[lab == c]
        for f in FACTOR_IDS:
            n = len(g)
            rows.append({"cluster": c, "n": n, "factor": f, "full_%": (g[f] == 3).mean() * 100,
                         "partial_%": (g[f] == 2).mean() * 100, "non_%": (g[f] == 1).mean() * 100,
                         "na_%": (g[f] == 0).mean() * 100})
    return pd.DataFrame(rows)


def distinguishing(X0, lab, top=4):
    out = {}
    impl = (X0.isin([2, 3])).astype(float).where(X0 != 0)
    for c in sorted(set(lab)):
        inside = impl[lab == c].mean()
        outside = impl[lab != c].mean()
        d = (inside - outside).dropna().sort_values(key=np.abs, ascending=False).head(top)
        out[c] = [(f, inside[f] * 100, outside[f] * 100) for f in d.index]
    return out


def main(best=("gower", "V2", True, None)):
    df = load_raw()
    names = df["Websites"].to_numpy()
    paper = df["Cluster"].to_numpy()
    V, _, _ = write_all(df)
    rng = np.random.default_rng(SEED + 4)
    rep = ["# 04 — Clustering validation (H6)", "",
           "Combinations: (paper metric, V0) = the paper; (Gower, V2) = corrected metric + structural-N/A "
           "recode; plus (Gower, V0) and (paper, V2) to separate the effect of the metric from that of the recode. "
           "Rows tagged `/109` repeat the analysis with LGTM and Tailscale removed: on the full sample their isolation "
           "dominates silhouette, k-selection and the permutation null, hiding whether any other structure exists. "
           f"Average linkage unless stated. Seeds derived from {SEED}.", ""]
    coph, sil_rows, gap_rows, ari_rows, boot_rows, null_rows, tree_rows, top_rows, out_rows = ([] for _ in range(9))
    Ds = {}
    all_names, all_paper = names, paper
    for mk, vk, sub in COMBOS:
        tag = ctag(mk, vk, sub)
        keep = ~np.isin(all_names, OUTLIERS) if sub else np.ones(len(all_names), bool)
        Xv = V[vk][keep]
        names, paper = all_names[keep], all_paper[keep]
        D = distance(Xv, mk)
        Ds[tag] = (D, keep)
        n = len(D)
        Ls, neg = linkages(D)
        cond = squareform(D, checks=False)
        for m, Z in Ls.items():
            coph.append({"combo": tag, "linkage": m, "cophenetic_r": float(cophenet(Z, cond)[0]),
                         "note": f"Ward on classical-MDS coords; negative-eigenvalue share {neg:.3f}" if m.startswith("ward") else ""})
        Z = Ls["average"]
        g = gaps(Z, n)
        for k in KS:
            lab = cut(Z, k)
            sizes = sorted(pd.Series(lab).value_counts().tolist(), reverse=True)
            sil_rows.append({"combo": tag, "k": k, "silhouette": sil(D, lab), "sizes": sizes,
                             "gap": float(g.loc[g.k == k, "gap"].iloc[0]),
                             "cut_low": float(g.loc[g.k == k, "cut_low"].iloc[0]),
                             "cut_high": float(g.loc[g.k == k, "cut_high"].iloc[0])})
        s = pd.DataFrame([r for r in sil_rows if r["combo"] == tag])
        k_sil = int(s.loc[s.silhouette.idxmax(), "k"])
        k_gap = int(s.loc[s.gap.idxmax(), "k"])
        # linkage sensitivity
        labs3 = {m: cut(Zm, 3) for m, Zm in Ls.items()}
        labsb = {m: cut(Zm, k_sil) for m, Zm in Ls.items()}
        ms = list(Ls)
        for i in range(len(ms)):
            for j in range(i + 1, len(ms)):
                ari_rows.append({"combo": tag, "pair": f"{ms[i]} vs {ms[j]}",
                                 "ARI_k3": adjusted_rand_score(labs3[ms[i]], labs3[ms[j]]),
                                 f"ARI_k_best_sil": adjusted_rand_score(labsb[ms[i]], labsb[ms[j]]), "k_best_sil": k_sil})
        for m in ms:
            ari_rows.append({"combo": tag, "pair": f"{m} vs paper labels", "ARI_k3": adjusted_rand_score(labs3[m], paper),
                             "ARI_k_best_sil": adjusted_rand_score(labsb[m], paper), "k_best_sil": k_sil})
        # bootstrap stability
        for k in sorted({3, k_sil}):
            base = relabel_by_size(cut(Z, k))
            jb = jaccard_boot(D, k, base, rng)
            for c, (mj, nb) in jb.items():
                boot_rows.append({"combo": tag, "k": k, "cluster": c, "size": int((base == c).sum()),
                                  "mean_jaccard": mj, "n_boot_present": nb,
                                  "verdict": "stable" if mj > 0.85 else "fairly stable" if mj > 0.75 else
                                  "weak" if mj >= 0.6 else "unstable"})
        # permutation null for silhouette
        obs_fixed = sil(D, cut(Z, k_sil))
        obs3 = sil(D, cut(Z, 3))
        nf, nmax, n3 = [], [], []
        for _ in range(N_NULL):
            P = permute_columns(Xv, rng)
            Dp = distance(P, mk)
            Zp = hclust(Dp, "average")
            ss = [sil(Dp, cut(Zp, k)) for k in KS]
            nf.append(ss[k_sil - 2]); n3.append(ss[1]); nmax.append(np.nanmax(ss))
        nf, nmax, n3 = map(np.array, (nf, nmax, n3))
        null_rows += [{"combo": tag, "test": f"silhouette at k={k_sil} (best k)", "observed": obs_fixed,
                       "null_mean": np.nanmean(nf), "null_95%": np.nanpercentile(nf, 95),
                       "p_one_sided": (np.sum(nf >= obs_fixed) + 1) / (N_NULL + 1)},
                      {"combo": tag, "test": "silhouette at k=3", "observed": obs3, "null_mean": np.nanmean(n3),
                       "null_95%": np.nanpercentile(n3, 95), "p_one_sided": (np.sum(n3 >= obs3) + 1) / (N_NULL + 1)},
                      {"combo": tag, "test": "max silhouette over k=2..10 (null also maximised)", "observed": s.silhouette.max(),
                       "null_mean": np.nanmean(nmax), "null_95%": np.nanpercentile(nmax, 95),
                       "p_one_sided": (np.sum(nmax >= s.silhouette.max()) + 1) / (N_NULL + 1)}]
        ti, top = tree_info(Z, names)
        ti.insert(0, "combo", tag); top.insert(0, "combo", tag)
        tree_rows.append(ti); top_rows.append(top)
        o = outliers(D, relabel_by_size(cut(Z, 3)), names)
        o.insert(0, "combo", tag)
        out_rows.append(o)
        # dendrogram figure
        fig, ax = plt.subplots(figsize=(22, 8))
        dendrogram(Z, labels=[str(x).strip() for x in names], leaf_rotation=90, leaf_font_size=6, ax=ax,
                   color_threshold=float(s.loc[s.k == 3, "cut_low"].iloc[0]) + 1e-9)
        for k in (3, k_sil):
            r = s[s.k == k].iloc[0]
            ax.axhline((r.cut_low + r.cut_high) / 2, ls="--", lw=0.8, color="k")
            ax.text(1, (r.cut_low + r.cut_high) / 2, f" k={k}", va="bottom", fontsize=8)
        ax.set_ylabel(f"{mk} distance (average linkage)")
        ax.set_title(f"Task 4 — Dendrogram, {tag}; cophenetic r = {coph[-4]['cophenetic_r']:.3f}")
        savefig(fig, f"t4_dendrogram_{tag.replace('/', '_')}")

    coph = pd.DataFrame(coph); sils = pd.DataFrame(sil_rows); aris = pd.DataFrame(ari_rows)
    boots = pd.DataFrame(boot_rows); nulls = pd.DataFrame(null_rows)
    trees = pd.concat(tree_rows); tops = pd.concat(top_rows); outs = pd.concat(out_rows)
    for nm, t in (("t4a_cophenetic", coph), ("t4b_k_selection", sils), ("t4c_linkage_ari", aris),
                  ("t4d_bootstrap_jaccard", boots), ("t4e_permutation_null_silhouette", nulls),
                  ("t4f_named_branches", trees), ("t4f_top_merges", tops), ("t4f_outliers", outs)):
        t.to_csv(TAB / f"{nm}.csv", index=False)

    # k-selection figure
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    for (mk, vk, sub) in COMBOS:
        t_ = ctag(mk, vk, sub)
        s = sils[sils.combo == t_]
        ls = "--" if sub else "-"
        axes[0].plot(s.k, s.silhouette, marker="o", ls=ls, label=t_)
        axes[1].plot(s.k, s.gap / s.cut_high.max(), marker="o", ls=ls, label=t_)
    axes[0].set_title("Silhouette (precomputed distances, average linkage)"); axes[0].set_xlabel("k")
    axes[1].set_title("Dendrogram merge-height gap at k (÷ root height)"); axes[1].set_xlabel("k")
    for a in axes:
        a.legend(fontsize=8); a.grid(alpha=0.3)
    fig.suptitle("Task 4b — k selection")
    fig.tight_layout()
    savefig(fig, "t4b_k_selection")

    # bootstrap figure
    fig, ax = plt.subplots(figsize=(10, 4.5))
    bb = boots[boots.k == 3]
    xl = [f"{r.combo}\nC{r.cluster} (n={r['size']})" for _, r in bb.iterrows()]
    ax.bar(range(len(bb)), bb.mean_jaccard, color=["#2a9d8f" if v > 0.85 else "#e9c46a" if v >= 0.6 else "#e76f51" for v in bb.mean_jaccard])
    ax.axhline(0.6, ls=":", color="k"); ax.axhline(0.85, ls="--", color="k")
    ax.set_xticks(range(len(bb)), xl, fontsize=7, rotation=45, ha="right")
    ax.set_ylabel("Mean bootstrap Jaccard"); ax.set_ylim(0, 1)
    ax.set_title(f"Task 4d — Cluster stability at k=3 ({N_BOOT} bootstrap resamples); 0.6 / 0.85 thresholds")
    savefig(fig, "t4d_bootstrap_jaccard_k3")

    # 4g profiles: the best-supported solution (max silhouette) and, for comparison, k=3 on the same combo
    names, paper = all_names, all_paper
    mk, vk, sub, kb = best
    btag = ctag(mk, vk, sub)
    D, keepb = Ds[btag]
    names, paper = all_names[keepb], all_paper[keepb]
    X0b = V["V0"][keepb]
    s = sils[sils.combo == btag]
    kb = kb or int(s.loc[s.silhouette.idxmax(), "k"])
    g_sections = []
    for tag_k, k_ in (("best", kb), ("k3", 3)):
        labb = relabel_by_size(cut(hclust(D, "average"), k_))
        prof = profile(X0b, labb)
        prof.to_csv(TAB / f"t4g_cluster_profile_{tag_k}_k{k_}.csv", index=False)
        dist = distinguishing(X0b, labb, top=6)
        memb = pd.DataFrame({"site": [str(x).strip() for x in names], "cluster": labb,
                             "paper_cluster": pd.Series(paper).map({1: "Standard", 2: "Selective", 3: "Experimental"})})
        # data-driven neutral names: largest = "Main group"; others named by the factors they most lack
        cname = {}
        for c, lst in dist.items():
            if c == 1:
                cname[c] = "Main group"
            else:
                lacks = [ID2NAME[f] for f, a, b in lst if a < b][:3]
                cname[c] = "Lacks " + ", ".join(lacks) if lacks else "Other"
        memb["cluster_name"] = memb.cluster.map(cname)
        memb.to_csv(TAB / f"t4g_membership_{tag_k}_k{k_}.csv", index=False)
        piv = prof.pivot(index="factor", columns="cluster", values="full_%")
        fig, ax = plt.subplots(figsize=(6 + 1.5 * k_, 9))
        im = ax.imshow(piv.values, cmap="viridis", vmin=0, vmax=100, aspect="auto")
        ax.set_yticks(range(28), [f"{f} {ID2NAME[f]}" for f in piv.index], fontsize=7)
        ax.set_xticks(range(k_), [f"C{c} (n={(labb == c).sum()})\n{cname[c][:28]}" for c in piv.columns], fontsize=7)
        for i in range(28):
            for j in range(k_):
                ax.text(j, i, f"{piv.values[i, j]:.0f}", ha="center", va="center", fontsize=6, color="w" if piv.values[i, j] < 60 else "k")
        fig.colorbar(im, ax=ax, label="% full match")
        ax.set_title(f"Task 4g — Cluster profiles, {btag}, k={k_} (% full match, V0 codes)")
        savefig(fig, f"t4g_cluster_profile_{tag_k}_k{k_}")
        sec = [f"### {btag}, k = {k_} ({'best-supported: max silhouette and max merge gap' if tag_k == 'best' else 'comparison with the paper’s k'})", "",
               "Sizes: " + str({int(a): int(b) for a, b in pd.Series(labb).value_counts().sort_index().items()}) + ". Cross-tab with the paper's labels:", "",
               md_table(pd.crosstab(memb.paper_cluster, memb.cluster), index=True), "",
               "Most distinguishing factors (implementation rate, i.e. partial or full, inside vs outside the cluster, %):", ""]
        for c, lst in dist.items():
            sec.append(f"- **C{c} — {cname[c]}** (n={(labb == c).sum()}): " + "; ".join(f"{f} {ID2NAME[f]} {a:.0f} vs {b:.0f}" for f, a, b in lst)
                       + (f". Members: {site_list(memb.site[labb == c])}" if (labb == c).sum() <= 25 else ""))
        sec += ["", f"Full profile (full/partial/non/N-A %): `tables/t4g_cluster_profile_{tag_k}_k{k_}.csv`; figure "
                f"`figures/t4g_cluster_profile_{tag_k}_k{k_}.png`.", ""]
        g_sections += sec

    rep += ["## 4a. Cophenetic correlation", "", md_table(coph, floatfmt="{:.3f}"), "",
            "## 4b. k selection (k = 2..10)", "",
            "`gap` = height of the merge that would reduce k → k−1 clusters minus the height of the merge that "
            "created the k-cluster partition (the range of cut heights that yields k). Figure: "
            "`figures/t4b_k_selection.png`.", "", md_table(sils, floatfmt="{:.4f}"), ""]
    for mk_, vk_, sub_ in COMBOS:
        t_ = ctag(mk_, vk_, sub_)
        s = sils[sils.combo == t_]
        rep.append(f"- **{t_}**: best k by silhouette = {int(s.loc[s.silhouette.idxmax(), 'k'])} "
                   f"(s = {s.silhouette.max():.3f}); best k by merge gap = {int(s.loc[s.gap.idxmax(), 'k'])}; "
                   f"k = 3 silhouette = {float(s.loc[s.k == 3, 'silhouette'].iloc[0]):.3f}, k = 3 gap = "
                   f"{float(s.loc[s.k == 3, 'gap'].iloc[0]):.4f}.")
    rep += ["", "## 4c. Linkage sensitivity (ARI)", "", md_table(aris, floatfmt="{:.3f}"), "",
            f"## 4d. Bootstrap stability ({N_BOOT} resamples, Hennig-style Jaccard on the unique resampled sites)", "",
            md_table(boots, floatfmt="{:.3f}"), "",
            f"## 4e. Permutation null for silhouette ({N_NULL} column-wise shuffles)", "",
            md_table(nulls, floatfmt="{:.4f}"), "",
            "## 4f. Outliers and small branches", "", "Top merges of each tree:", "", md_table(tops, floatfmt="{:.4f}"), "",
            "Named branches:", "", md_table(trees, floatfmt="{:.4f}"), "",
            "Sites whose mean distance to their own k=3 cluster exceeds that cluster's 95th percentile:", "",
            md_table(outs, floatfmt="{:.4f}"), "",
            "## 4g. Cluster profiles", ""] + g_sections + ["## Interpretation (analyst notes)", "",
            "See `FINDINGS.md` for the H6 verdict."]
    write_report("04_clustering.md", "\n".join(rep))
    print("task4 done")


if __name__ == "__main__":
    main()
