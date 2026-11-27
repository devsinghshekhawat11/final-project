"""Cluster validation for agglomerative clustering on a precomputed distance matrix."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import cophenet, fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.metrics import adjusted_rand_score, silhouette_score

from .config import SEED
from .metrics import permute_columns

DEFAULT_LINKAGES = ("average", "complete", "single", "ward_on_mds")


def classical_mds(D: np.ndarray):
    """Torgerson MDS: coordinates on the positive eigen-dimensions, plus the share of |eigenvalue| mass
    that is negative (how far D is from Euclidean)."""
    n = D.shape[0]
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ (D ** 2) @ J
    w, V = np.linalg.eigh(B)
    idx = np.argsort(w)[::-1]
    w, V = w[idx], V[:, idx]
    pos = w > 1e-10
    return V[:, pos] * np.sqrt(w[pos]), float(np.abs(w[w < -1e-10]).sum() / np.abs(w).sum())


def link(D: np.ndarray, method: str = "average"):
    """Linkage matrix. 'ward_on_mds' runs Ward on classical-MDS coordinates of D."""
    if method == "ward_on_mds":
        coords, _ = classical_mds(D)
        return linkage(coords, method="ward")
    return linkage(squareform(D, checks=False), method=method)


def cut(Z, k: int) -> np.ndarray:
    return fcluster(Z, k, criterion="maxclust")


def relabel_by_size(lab) -> np.ndarray:
    s = pd.Series(lab)
    order = s.value_counts().index.tolist()
    return s.map({o: i for i, o in enumerate(order, start=1)}).to_numpy()


def silhouette(D, lab) -> float:
    k = len(set(lab))
    if k < 2 or k >= len(lab):
        return float("nan")
    return float(silhouette_score(D, lab, metric="precomputed"))


def merge_gaps(Z, n: int, k_range) -> pd.DataFrame:
    """Range of cut heights giving exactly k clusters: height(merge k->k-1) - height(merge k+1->k)."""
    h = Z[:, 2]
    return pd.DataFrame([{"k": k, "cut_low": h[n - k - 1], "cut_high": h[n - k], "gap": h[n - k] - h[n - k - 1]}
                         for k in k_range])


def bootstrap_jaccard(D, base_labels, k, method, n_boot, rng) -> pd.DataFrame:
    """Hennig (2007) clusterboot-style stability: resample sites with replacement, re-cluster, and for each
    original cluster take the best Jaccard match among bootstrap clusters (on the unique resampled sites)."""
    n = len(base_labels)
    J = {c: [] for c in sorted(set(base_labels))}
    for _ in range(n_boot):
        idx = rng.choice(n, n, replace=True)
        lb = cut(link(D[np.ix_(idx, idx)], method), k)
        first = {}
        for i, l in zip(idx, lb):
            first.setdefault(i, l)
        uniq = np.array(sorted(first))
        bl = np.array([first[i] for i in uniq])
        for c in J:
            C = set(uniq[base_labels[uniq] == c])
            if C:
                J[c].append(max(len(C & set(uniq[bl == b])) / len(C | set(uniq[bl == b])) for b in set(bl)))
    return pd.DataFrame([{"k": k, "cluster": c, "size": int((base_labels == c).sum()),
                          "mean_jaccard": float(np.mean(v)) if v else np.nan, "n_boot_present": len(v)}
                         for c, v in J.items()])


def cluster_validation(dist, k_range=range(2, 11), linkages=DEFAULT_LINKAGES, n_boot: int = 500,
                       n_perm: int = 500, seed: int = SEED, data=None, dist_fn=None, ref_k: int = 3,
                       method: str = "average") -> dict:
    """Validate agglomerative clustering of a precomputed distance matrix.

    Parameters
    ----------
    dist     : (n, n) distance matrix.
    k_range  : candidate numbers of clusters.
    linkages : linkages compared by cophenetic correlation and ARI ('ward_on_mds' = Ward on classical MDS).
    n_boot   : bootstrap resamples for cluster stability (Jaccard), at ref_k and the selected k.
    n_perm   : column-permutation null for the silhouette; needs `data` (n x p codes) and `dist_fn`
               (codes -> distance matrix). The null is maximised over k_range, like the observed value.
    ref_k    : the reference solution (the paper's k = 3).
    method   : the primary linkage (the paper's 'average').

    Returns a dict with: per_k, selected_k (max silhouette), selected_k_gap (max merge gap), cophenetic,
    ari, bootstrap, null, labels {k: labels}, linkage (primary Z), neg_eig_share.
    """
    rng = np.random.default_rng(seed)
    D = np.asarray(dist, float)
    n = D.shape[0]
    k_range = list(k_range)
    Zs = {m: link(D, m) for m in linkages}
    Z = Zs[method] if method in Zs else link(D, method)
    cond = squareform(D, checks=False)
    _, neg = classical_mds(D)
    coph = pd.DataFrame([{"linkage": m, "cophenetic_r": float(cophenet(Zm, cond)[0])} for m, Zm in Zs.items()])
    gaps = merge_gaps(Z, n, k_range)
    per_k = []
    for k in k_range:
        lab = cut(Z, k)
        per_k.append({"k": k, "silhouette": silhouette(D, lab),
                      "sizes": sorted(pd.Series(lab).value_counts().tolist(), reverse=True)})
    per_k = pd.DataFrame(per_k).merge(gaps, on="k")
    k_sel = int(per_k.loc[per_k.silhouette.idxmax(), "k"])
    k_gap = int(per_k.loc[per_k.gap.idxmax(), "k"])
    ks = sorted({ref_k, k_sel})
    labels = {k: relabel_by_size(cut(Z, k)) for k in ks}
    ari = []
    names = list(Zs)
    for k in ks:
        labs = {m: cut(Zm, k) for m, Zm in Zs.items()}
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                ari.append({"k": k, "pair": f"{names[i]} vs {names[j]}",
                            "ari": float(adjusted_rand_score(labs[names[i]], labs[names[j]]))})
    ari = pd.DataFrame(ari)
    boot = pd.concat([bootstrap_jaccard(D, labels[k], k, method, n_boot, rng) for k in ks], ignore_index=True) \
        if n_boot else pd.DataFrame()
    null = {}
    if n_perm and data is not None and dist_fn is not None:
        X = np.asarray(data)
        null_sil = np.full((n_perm, len(k_range)), np.nan)
        for b in range(n_perm):
            Dp = dist_fn(permute_columns(X, rng))
            Zp = link(Dp, method)
            null_sil[b] = [silhouette(Dp, cut(Zp, k)) for k in k_range]
        nmax = np.nanmax(null_sil, axis=1)
        obs = float(per_k.silhouette.max())
        null = {"observed_max_silhouette": obs, "null_max_mean": float(nmax.mean()),
                "null_max_p95": float(np.percentile(nmax, 95)),
                "p_max_over_k": float((np.sum(nmax >= obs) + 1) / (n_perm + 1)), "n_perm": n_perm}
        per_k["null_mean"] = np.nanmean(null_sil, axis=0)
        per_k["null_p05"] = np.nanpercentile(null_sil, 5, axis=0)
        per_k["null_p95"] = np.nanpercentile(null_sil, 95, axis=0)
        per_k["p_at_k"] = [(np.sum(null_sil[:, i] >= per_k.silhouette.iloc[i]) + 1) / (n_perm + 1)
                           for i in range(len(k_range))]
    return {"per_k": per_k, "selected_k": k_sel, "selected_k_gap": k_gap, "cophenetic": coph, "ari": ari,
            "bootstrap": boot, "null": null, "labels": labels, "linkage": Z, "neg_eig_share": neg}
