"""Factor-set variants V0, V1, V1b, V2, V2-alt (Tasks 2d and 3c).

Each variant is a DataFrame indexed by site name whose columns are factor codes (0 = N/A, 1..3).
V2-alt additionally carries DEL_LEVEL (count of F24-F28 satisfied, 0..5); `metric_matrix` converts
it to the scale each metric needs so that 0 is never confused with N/A.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import DERIVED, FACTOR_IDS, load_raw

DEL_GROUP = ["F24", "F25", "F26", "F27", "F28"]


def v0(df=None) -> pd.DataFrame:
    df = load_raw() if df is None else df
    return df.set_index("Websites")[FACTOR_IDS].astype(int)


def v1(df=None, log=None) -> pd.DataFrame:
    X = v0(df).copy()
    agree = (X["F09"] == X["F10"]).mean()
    if agree == 1.0:
        merged = X["F09"].rename("F09+F10")
        X = X.drop(columns=["F09", "F10"])
        X.insert(8, "F09+F10", merged)
        if log is not None:
            log.append("V1: F09 and F10 agree on 100% of sites -> merged into one column 'F09+F10'.")
    elif log is not None:
        log.append(f"V1: F09/F10 agreement {agree:.3f} < 1 -> kept both columns.")
    for f in ("F20", "F21"):
        X[f] = X[f].map({0: 0, 1: 1, 2: 3, 3: 3})  # binary 'accepted at login'
    return X


def v1b(df=None) -> pd.DataFrame:
    return v1(df).drop(columns=["F20", "F21"])


def v2(df=None, changes: list | None = None) -> pd.DataFrame:
    """V1 + structural N/A recodes. `changes` collects (site, factor, old, new, rule)."""
    X = v1(df).copy()
    ch = [] if changes is None else changes

    def recode(mask, cols, rule):
        for c in cols:
            hit = mask & (X[c] == 0)
            for s in X.index[hit]:
                ch.append((s, c, 0, 1, rule))
            X.loc[hit, c] = 1

    recode(X["F24"] == 1, ["F25", "F26", "F27", "F28"], "F24 non-match -> F25-F28 N/A->1")
    recode(X["F23"] == 1, ["F15", "F16"], "F23 non-match -> F15,F16 N/A->1")
    recode(X["F15"] == 1, ["F16"], "F15 non-match -> F16 N/A->1")
    return X


def v2alt(df=None) -> pd.DataFrame:
    X = v2(df)
    level = X[DEL_GROUP].isin([2, 3]).sum(axis=1)
    X = X.drop(columns=DEL_GROUP)
    X["DEL_LEVEL"] = level
    return X


def metric_matrix(X: pd.DataFrame, metric: str):
    """Return (matrix, gower_ranges). metric in {'paper', 'gower'}."""
    cols = list(X.columns)
    A = X.to_numpy(dtype=float)
    ranges = np.full(len(cols), 2.0)
    if "DEL_LEVEL" in cols:
        j = cols.index("DEL_LEVEL")
        if metric == "paper":
            A[:, j] = 1 + 2 * A[:, j] / 5  # map 0..5 onto the 1..3 scale; never 0 (=N/A)
        else:
            A[:, j] = A[:, j] + 1  # 1..6, range 5
            ranges[j] = 5.0
    if metric == "paper" and "DEL_LEVEL" not in cols:
        A = A.astype(np.int64)
    return A, ranges


def all_variants(df=None, log=None, changes=None) -> dict[str, pd.DataFrame]:
    df = load_raw() if df is None else df
    return {"V0": v0(df), "V1": v1(df, log), "V1b": v1b(df), "V2": v2(df, changes), "V2-alt": v2alt(df)}


def distance(X: pd.DataFrame, metric: str) -> np.ndarray:
    from common import gower_ordinal, paper_metric
    A, ranges = metric_matrix(X, metric)
    return paper_metric(A) if metric == "paper" else gower_ordinal(A, ranges)


def write_all(df=None):
    log, changes = [], []
    V = all_variants(df, log, changes)
    for k, X in V.items():
        X.to_csv(DERIVED / f"{k}.csv")
    pd.DataFrame(changes, columns=["site", "factor", "old", "new", "rule"]).to_csv(DERIVED / "V2_recoded_cells.csv", index=False)
    return V, log, changes
