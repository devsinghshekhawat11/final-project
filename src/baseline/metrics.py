"""Distance and consistency metrics for the baseline.

All functions accept a DataFrame (factor columns = columns starting with 'F') or a 2-D integer array.
Code 0 = not applicable and is excluded pairwise.
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd

from .config import THEORETICAL_MAX_RMS
from .rounding import pct_half_even, pct_half_up


def _matrix(df) -> np.ndarray:
    if isinstance(df, pd.DataFrame):
        cols = [c for c in df.columns if c.startswith("F")]
        return df[cols].to_numpy()
    return np.asarray(df)


# ----------------------------------------------------------------------------- distances
def rms_distance(df, scale: str = "theoretical") -> np.ndarray:
    """The authors' 'adjusted Euclidean distance' (euclidean-distance.py):
    d(x, y) = sqrt( sum_{f: x_f != 0 and y_f != 0} (x_f - y_f)^2 / #{such f} ).

    Integer codes are summed exactly, so scale='none' is bit-identical to the authors' double loop.
    scale: 'theoretical' -> divide by 2 (the largest possible value on 1..3 codes; BASELINE)
           'observed_max' -> divide by the matrix maximum (the paper's normalisation)
           'none' -> raw RMS
    NaN where two sites share no applicable factor.
    """
    X = _matrix(df)
    if np.issubdtype(X.dtype, np.integer):
        X = X.astype(np.int64)
        M = (X != 0).astype(np.int64)
    else:
        X = X.astype(float)
        M = (X != 0).astype(float)
    XM = X * M
    S = (XM * XM) @ M.T + M @ (XM * XM).T - 2 * (XM @ XM.T)
    C = M @ M.T
    with np.errstate(invalid="ignore", divide="ignore"):
        D = np.sqrt(np.clip(S, 0, None) / C)
    np.fill_diagonal(D, 0.0)
    if scale == "theoretical":
        return D / THEORETICAL_MAX_RMS
    if scale == "observed_max":
        return D / np.nanmax(D)
    if scale == "none":
        return D
    raise ValueError("scale must be 'theoretical', 'observed_max' or 'none'")


def gower_matrix(df, ranges="theoretical") -> np.ndarray:
    """Gower distance for ordinal codes (sensitivity analysis only).
    d(x, y) = mean over co-applicable factors of |x_f - y_f| / range_f.
    ranges='theoretical' uses 2 for every factor (codes 1..3); 'observed' uses each column's observed
    range among applicable sites; or pass an array of per-factor ranges.
    """
    X = _matrix(df).astype(float)
    n, p = X.shape
    if isinstance(ranges, str):
        if ranges == "theoretical":
            r = np.full(p, 2.0)
        elif ranges == "observed":
            r = np.array([np.ptp(X[X[:, j] != 0, j]) if (X[:, j] != 0).any() else 1.0 for j in range(p)])
            r[r == 0] = 1.0
        else:
            raise ValueError("ranges must be 'theoretical', 'observed' or an array")
    else:
        r = np.asarray(ranges, float)
    num = np.zeros((n, n))
    cnt = np.zeros((n, n))
    for j in range(p):
        m = X[:, j] != 0
        mm = np.outer(m, m)
        num += np.where(mm, np.abs(X[:, j][:, None] - X[:, j][None, :]) / r[j], 0.0)
        cnt += mm
    with np.errstate(invalid="ignore", divide="ignore"):
        G = num / cnt
    np.fill_diagonal(G, 0.0)
    return G


def upper(D: np.ndarray) -> np.ndarray:
    v = D[np.triu_indices_from(D, k=1)]
    return v[~np.isnan(v)]


def distance_summary(D: np.ndarray) -> dict:
    """The paper's summary statistics. Mode = most frequent exact value (the authors' scipy.stats.mode
    on unrounded floats); see `mode_sensitivity` for alternatives."""
    v = upper(D)
    vals, cnt = np.unique(np.round(v, 12), return_counts=True)
    return {"mean": float(v.mean()), "median": float(np.median(v)), "mode_exact": float(vals[cnt.argmax()]),
            "mode_exact_count": int(cnt.max()), "sd": float(v.std(ddof=1)), "min": float(v.min()),
            "max": float(v.max()), "n_pairs": int(v.size)}


def mode_sensitivity(D: np.ndarray, widths=(0.005, 0.01, 0.02, 0.025, 0.05, 0.1)) -> pd.DataFrame:
    v = upper(D)
    rows = []
    vals, cnt = np.unique(np.round(v, 12), return_counts=True)
    rows.append({"method": "most frequent exact value (authors' method)", "mode": vals[cnt.argmax()], "count": int(cnt.max())})
    for dec in (3, 2):
        s = pd.Series(np.round(v, dec)).value_counts()
        rows.append({"method": f"values rounded to {dec} decimals", "mode": float(s.index[0]), "count": int(s.iloc[0])})
    for w in widths:
        edges = np.arange(0, v.max() + w + 1e-12, w)
        h, e = np.histogram(v, bins=edges)
        i = h.argmax()
        rows.append({"method": f"histogram bin width {w} (bin centre)", "mode": (e[i] + e[i + 1]) / 2, "count": int(h[i])})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- per-factor
def per_factor_consistency(df) -> pd.DataFrame:
    """Per factor: counts of full/partial/non/N-A, share of applicable site pairs with identical codes
    (sum_k n_k(n_k-1) / a(a-1)), and Shannon entropy over {1,2,3} normalised by log 3."""
    if not isinstance(df, pd.DataFrame):
        raise TypeError("pass a DataFrame with factor columns")
    rows = []
    for f in [c for c in df.columns if c.startswith("F")]:
        x = df[f]
        n = {k: int((x == k).sum()) for k in (0, 1, 2, 3)}
        a = n[1] + n[2] + n[3]
        agree = sum(c * (c - 1) for c in (n[1], n[2], n[3])) / (a * (a - 1)) if a > 1 else np.nan
        p = np.array([n[1], n[2], n[3]], float) / a if a else np.array([])
        p = p[p > 0]
        H = float(-(p * np.log(p)).sum() / math.log(3)) if a else np.nan
        rows.append({"factor": f, "full": n[3], "partial": n[2], "non": n[1], "na": n[0], "n_applicable": a,
                     "agreement": agree, "entropy": H})
    return pd.DataFrame(rows)


def implementation_rates(df, groupby=None, partial: str = "separate", rounding: str = "half_up") -> pd.DataFrame:
    """Implementation rates per factor (and per group if `groupby` is a column name).

    partial='as_implemented' -> the paper's rate (full + partial) / (applicable), one column;
    partial='separate'       -> also full-only rate and the full/partial/non/N-A counts.
    rounding: 'half_up' (baseline), 'half_even' (Python round on the exact rate) or 'ceil' (authors'
    cluster-analysis.py). Undefined rates (no applicable site) are <NA> (nullable Int64; display as '–').
    """
    fcols = [c for c in df.columns if c.startswith("F")]
    groups = [(None, df)] if groupby is None else list(df.groupby(groupby))
    rnd = {"half_up": pct_half_up, "half_even": pct_half_even,
           "ceil": lambda a, b: None if b == 0 else -((-100 * a) // b)}[rounding]
    rows = []
    for g, d in groups:
        for f in fcols:
            x = d[f]
            full, part, non, na = (int((x == k).sum()) for k in (3, 2, 1, 0))
            den = full + part + non
            r = {"group": g, "factor": f, "n_sites": len(d), "denominator": den,
                 "rate_full_plus_partial": rnd(full + part, den),
                 "rate_exact": (full + part) / den * 100 if den else np.nan}
            if partial == "separate":
                r.update({"full": full, "partial": part, "non": non, "na": na, "rate_full_only": rnd(full, den)})
            elif partial != "as_implemented":
                raise ValueError("partial must be 'separate' or 'as_implemented'")
            rows.append(r)
    out = pd.DataFrame(rows)
    for c in ("rate_full_plus_partial", "rate_full_only"):
        if c in out:
            out[c] = out[c].astype("Int64")  # undefined -> <NA> (display as '–')
    if groupby is None:
        out = out.drop(columns="group")
    return out


# ----------------------------------------------------------------------------- marginal null
def permute_columns(X: np.ndarray, rng) -> np.ndarray:
    P = X.copy()
    for j in range(X.shape[1]):
        P[:, j] = X[rng.permutation(X.shape[0]), j]
    return P


def mean_distance_null(df, dist_fn, n_perm: int, rng) -> dict:
    """Observed mean pairwise distance vs a null that shuffles each factor column independently
    (keeps every factor's distribution, destroys between-factor structure)."""
    X = _matrix(df)
    obs = upper(dist_fn(X)).mean()
    null = np.array([upper(dist_fn(permute_columns(X, rng))).mean() for _ in range(n_perm)])
    p = (np.sum(np.abs(null - null.mean()) >= abs(obs - null.mean())) + 1) / (n_perm + 1)
    return {"observed": float(obs), "null_mean": float(null.mean()), "null_sd": float(null.std(ddof=1)),
            "rel_diff_pct": float((obs - null.mean()) / null.mean() * 100), "p_two_sided": float(p), "n_perm": n_perm}
