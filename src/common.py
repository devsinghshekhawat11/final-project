"""Shared helpers: paths, data loading, distance metrics, clustering, figure saving.

All analysis code reads ONLY from data/raw/ (read-only copies of the Zenodo record 20709272).
"""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
DERIVED = ROOT / "data" / "derived"
FIG = ROOT / "figures"
TAB = ROOT / "tables"
REP = ROOT / "reports"
for _d in (DERIVED, FIG, TAB, REP):
    _d.mkdir(parents=True, exist_ok=True)

SEED = 20260725  # single global seed; every RNG is derived from it
META_COLS = ["Websites", "Cluster", "Ranking", "URL", "Category"]

FACTOR_NAMES = [
    "Promotion", "Priority", "HSK-Awareness", "Educational-Resources", "Naming-Conventions",
    "Registration-Setup", "OTP-Setup", "Settings-Setup", "HSK-Setup", "Cross-Device-Setup",
    "Recovery-Setup", "Multicreation", "Setup-Authentication", "Setup-Notification", "Update-Option",
    "Update-Notification", "Sign-In-UI", "Autofill-Feature", "Fallback-Authentication",
    "Cross-Device-Usage", "HSK-Usage", "Mobile-App-Usage", "Management-UI", "Delete-Option",
    "Authenticator-Cleanup", "Deletion-Authentication", "Deletion-Notification", "Deletion-Confirmation",
]
FACTOR_IDS = [f"F{i:02d}" for i in range(1, 29)]
ID2NAME = dict(zip(FACTOR_IDS, FACTOR_NAMES))
PATTERN = dict(zip(FACTOR_IDS, [
    "RP", "RP", "SP", "AP", "AP", "OP", "OP", "RP", "SP", "OP", "OP", "OP", "AP", "OP", "AP", "OP",
    "RP", "RP", "RP", "OP", "SP", "OP", "RP", "RP", "OP", "AP", "OP", "OP"]))

PAPER_CLUSTER_NAMES = {1: "Standard", 2: "Selective", 3: "Experimental"}
PAPER_SELECTIVE = ["PayPal", "Target", "Best Buy", "Pixiv", "Shop", "Konami", "Sumup", "Money Forward",
                   "Cash App", "Link", "Lnk", "Free Tax USA", "Webull", "Syncfusion", "Marshmallow",
                   "Marketcircle", "Lowes", "Nintendo", "Binance", "OneLog"]
PAPER_EXPERIMENTAL = ["Tailscale", "LGTM"]

# Paper values (Table 2, Table 3, summary statistics) as given in the task brief.
PAPER_T2 = dict(zip(FACTOR_IDS, [90, 36, 43, 51, 93, 25, 7, 97, 82, 82, 3, 95, 30, 80, 47, 53, 84, 42, 98,
                                 96, 96, 63, 93, 97, 23, 30, 69, 91]))
_t3 = """93/90/0 36/35/50 50/20/0 50/65/0 93/95/100 27/10/100 5/20/0 100/95/0 100/0/100 100/0/100 3/6/0
99/85/0 31/25/50 80/90/0 56/11/0 55/50/0 88/65/100 40/60/0 99/100/50 100/80/100 100/80/100 68/42/100
97/85/0 99/100/0 21/35/0 33/15/0 68/75/0 91/90/0""".split()
PAPER_T3 = {f: tuple(int(v) for v in s.split("/")) for f, s in zip(FACTOR_IDS, _t3)}
PAPER_T3_AVG = (67, 54, 34)
PAPER_STATS = {"mode": 0.55, "mean": 0.57, "median": 0.56}


def load_raw() -> pd.DataFrame:
    """analyze.xlsx with factor columns renamed F01..F28 (column order verified in Step 0)."""
    df = pd.read_excel(RAW / "analyze.xlsx")
    fac_cols = [c for c in df.columns if c not in META_COLS]
    assert [c.strip() for c in fac_cols] == FACTOR_NAMES, "factor column order changed"
    df = df.rename(columns=dict(zip(fac_cols, FACTOR_IDS)))
    return df


def factor_matrix(df: pd.DataFrame, cols=None) -> np.ndarray:
    cols = cols or [c for c in df.columns if c.startswith("F") or c.startswith("V")]
    return df[cols].to_numpy(dtype=np.int64)


def paper_labels(df: pd.DataFrame) -> np.ndarray:
    """Cluster labels stored in analyze.xlsx (1=Standard, 2=Selective, 3=Experimental)."""
    return df["Cluster"].to_numpy()


# --------------------------------------------------------------------------- distances
def rms_distance(X: np.ndarray) -> np.ndarray:
    """Authors' 'adjusted Euclidean distance': sqrt(sum_{co-applicable} (x-y)^2 / #co-applicable).

    Computed with integer arithmetic so the result is bit-identical to the authors' double loop.
    0 = not applicable. NaN if no co-applicable factor.
    """
    X = np.asarray(X, dtype=np.int64)
    M = (X != 0).astype(np.int64)
    XM = X * M
    X2 = XM * XM
    S = X2 @ M.T + M @ X2.T - 2 * (XM @ XM.T)
    C = M @ M.T
    with np.errstate(invalid="ignore", divide="ignore"):
        D = np.sqrt(S / C)
    np.fill_diagonal(D, 0.0)
    return D


def rms_distance_float(X: np.ndarray) -> np.ndarray:
    """Same metric for non-integer codes (used by the V2-alt deletion-level rescaling)."""
    X = np.asarray(X, dtype=float)
    M = (X != 0).astype(float)
    XM = X * M
    S = (XM ** 2) @ M.T + M @ (XM ** 2).T - 2 * (XM @ XM.T)
    C = M @ M.T
    with np.errstate(invalid="ignore", divide="ignore"):
        D = np.sqrt(np.clip(S, 0, None) / C)
    np.fill_diagonal(D, 0.0)
    return D


def paper_metric(X: np.ndarray) -> np.ndarray:
    """RMS distance divided by its maximum (paper's 0-1 rescaling)."""
    D = rms_distance(X) if np.issubdtype(np.asarray(X).dtype, np.integer) else rms_distance_float(X)
    return D / np.nanmax(D)


def gower_ordinal(X: np.ndarray, ranges=None) -> np.ndarray:
    """Gower distance for ordinal codes. 0 = not applicable (excluded pairwise).

    d_ij = mean over co-applicable factors f of |x_if - x_jf| / range_f.
    `ranges` defaults to the theoretical range of each column's coding scale (2 for 1..3), so the
    scale is absolute and does not depend on which sites are in the sample.
    """
    X = np.asarray(X, dtype=float)
    n, p = X.shape
    if ranges is None:
        ranges = np.full(p, 2.0)
    num = np.zeros((n, n))
    cnt = np.zeros((n, n))
    for f in range(p):
        x = X[:, f]
        m = x != 0
        mm = np.outer(m, m)
        num += np.where(mm, np.abs(x[:, None] - x[None, :]) / ranges[f], 0.0)
        cnt += mm
    with np.errstate(invalid="ignore", divide="ignore"):
        G = num / cnt
    np.fill_diagonal(G, 0.0)
    return G


def upper(D: np.ndarray) -> np.ndarray:
    v = D[np.triu_indices_from(D, k=1)]
    return v[~np.isnan(v)]


def summary_stats(D: np.ndarray) -> dict:
    v = upper(D)
    vals, counts = np.unique(v, return_counts=True)
    return {"mean": float(v.mean()), "median": float(np.median(v)), "mode_exact": float(vals[counts.argmax()]),
            "mode_r2": float(pd.Series(np.round(v, 2)).mode().iloc[0]), "min": float(v.min()),
            "max": float(v.max()), "sd": float(v.std(ddof=1))}


# --------------------------------------------------------------------------- clustering
def hclust(D: np.ndarray, method: str = "average"):
    from scipy.cluster.hierarchy import linkage
    from scipy.spatial.distance import squareform
    return linkage(squareform(D, checks=False), method=method)


def cut(Z, k: int) -> np.ndarray:
    from scipy.cluster.hierarchy import fcluster
    return fcluster(Z, k, criterion="maxclust")


def relabel_by_size(labels: np.ndarray) -> np.ndarray:
    """Relabel clusters 1..k by decreasing size (ties broken by first appearance)."""
    s = pd.Series(labels)
    order = s.value_counts(sort=True).index.tolist()
    m = {old: new for new, old in enumerate(order, start=1)}
    return s.map(m).to_numpy()


def classical_mds(D: np.ndarray):
    """Torgerson classical MDS. Returns coordinates (positive eigen-dimensions) and the share of
    negative eigenvalue mass (non-Euclidean-ness of D)."""
    n = D.shape[0]
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ (D ** 2) @ J
    w, V = np.linalg.eigh(B)
    idx = np.argsort(w)[::-1]
    w, V = w[idx], V[:, idx]
    pos = w > 1e-10
    coords = V[:, pos] * np.sqrt(w[pos])
    neg_share = float(np.abs(w[w < -1e-10]).sum() / np.abs(w).sum())
    return coords, neg_share


def ward_on_mds(D: np.ndarray):
    from scipy.cluster.hierarchy import linkage
    coords, neg = classical_mds(D)
    return linkage(coords, method="ward"), coords, neg


# --------------------------------------------------------------------------- output helpers
def savefig(fig, stem: str):
    fig.savefig(FIG / f"{stem}.png", dpi=200, bbox_inches="tight")
    fig.savefig(FIG / f"{stem}.svg", bbox_inches="tight")
    import matplotlib.pyplot as plt
    plt.close(fig)


def md_table(df: pd.DataFrame, floatfmt: str = "{:.3f}", index: bool = False) -> str:
    d = df.reset_index() if index else df
    cols = [str(c) for c in d.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in d.iterrows():
        cells = []
        for v in r.values:
            if isinstance(v, (float, np.floating)):
                cells.append("" if np.isnan(v) else floatfmt.format(v))
            else:
                cells.append(str(v))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def write_report(name: str, text: str):
    (REP / name).write_text(text.strip() + "\n", encoding="utf-8")


def site_list(names) -> str:
    return ", ".join(str(n).strip() for n in names)
