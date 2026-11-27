"""Building and loading the baseline datasets.

Variants (all 111 sites; 0 = not applicable, 1 = non-match, 2 = partial, 3 = full):

    V0              the authors' 28 factors, unchanged
    V1-merge-only   F09 and F10 merged into F09_F10 (27 factors); F20/F21 untouched
    V1  (BASELINE)  V1-merge-only + F20/F21 recoded to "accepted at login" (2,3 -> 3; 1 -> 1)
    V2              V1 + structural N/A recoded to non-match (sensitivity only):
                    F24 = 1 -> F25..F28 N/A -> 1;  F23 = 1 -> F15, F16 N/A -> 1;  F15 = 1 -> F16 N/A -> 1
"""
from __future__ import annotations

import pandas as pd

from . import config
from .factors import IDS, MERGED

META = ["site", "rank", "category"]
VARIANTS = ("V0", "V1-merge-only", "V1", "V2")


def read_raw() -> pd.DataFrame:
    """analyze.xlsx -> tidy frame (site, rank, category, url, paper_cluster, F01..F28)."""
    df = pd.read_excel(config.RAW_DIR / "analyze.xlsx")
    meta = ["Websites", "Cluster", "Ranking", "URL", "Category"]
    fac = [c for c in df.columns if c not in meta]
    assert len(fac) == 28, "expected 28 factor columns"
    out = pd.DataFrame({"site": df["Websites"], "rank": df["Ranking"], "category": df["Category"],
                        "url": df["URL"], "paper_cluster": df["Cluster"]})
    for fid, col in zip(IDS, fac):
        out[fid] = df[col].astype(int)
    return out


def rule_exception_cells(v0: pd.DataFrame) -> pd.DataFrame:
    """Cells that depart from the paper's stated F20/F21 coding rule.

    Rule (paper, Sec. 4.1.3): F20 is 'partial' if F10 is not supported; F21 is 'partial' if F09 is not
    supported. Departures: (i) partial although the setup factor is supported; (ii) setup factor not
    supported but usage factor not coded partial.
    """
    rows = []
    for use, setup in (("F20", "F10"), ("F21", "F09")):
        for _, r in v0.iterrows():
            if r[use] == 2 and r[setup] != 1:
                rows.append((r["site"], use, int(r[use]), setup, int(r[setup]),
                             f"{use} coded partial (2) although {setup} = {int(r[setup])} (supported)"))
            elif r[setup] == 1 and r[use] != 2:
                rows.append((r["site"], use, int(r[use]), setup, int(r[setup]),
                             f"{setup} = 1 (not supported) but {use} coded {int(r[use])}, not partial (2)"))
    return pd.DataFrame(rows, columns=["site", "factor", "code", "rule_factor", "rule_factor_code", "departure"])


def derive(v0: pd.DataFrame, variant: str) -> pd.DataFrame:
    """Derive a variant from a V0 frame (metadata columns are carried through)."""
    if variant == "V0":
        return v0.copy()
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}; choose from {VARIANTS}")
    x = v0.copy()
    if not (x["F09"] == x["F10"]).all():
        raise ValueError("F09 and F10 differ on some sites; the merge is not valid for this data")
    pos = list(x.columns).index("F09")
    merged = x["F09"].copy()
    x = x.drop(columns=["F09", "F10"])
    x.insert(pos, MERGED, merged)
    if variant == "V1-merge-only":
        return x
    for f in ("F20", "F21"):
        x[f] = x[f].map({0: 0, 1: 1, 2: 3, 3: 3}).astype(int)
    if variant == "V1":
        return x
    # V2
    def rec(mask, cols):
        for c in cols:
            x.loc[mask & (x[c] == 0), c] = 1
    rec(x["F24"] == 1, ["F25", "F26", "F27", "F28"])
    rec(x["F23"] == 1, ["F15", "F16"])
    rec(x["F15"] == 1, ["F16"])
    return x


def factor_columns(df: pd.DataFrame) -> list[str]:
    return [c for c in df.columns if c.startswith("F")]


def build_frames() -> dict[str, pd.DataFrame]:
    """Build baseline_V0 and baseline_V1 frames (with flags) from the raw data."""
    raw = read_raw()
    exc = rule_exception_cells(raw)
    flags = pd.DataFrame({"site": raw["site"]})
    flags["outlier_flag"] = raw["site"].isin(config.OUTLIER_SITES).astype(int)
    flags["rule_exception_flag"] = raw["site"].isin(set(exc["site"])).astype(int)
    out = {}
    for v in ("V0", "V1"):
        d = derive(raw.drop(columns=["url", "paper_cluster"]), v)
        d = d.merge(flags, on="site", how="left")
        if v == "V0":
            d.insert(3, "paper_cluster", raw["paper_cluster"].to_numpy())
        out[v] = d
    return out


def load_baseline(variant: str = "V1", drop_outliers: bool = False, data_dir=None) -> pd.DataFrame:
    """Load a baseline variant.

    'V1' and 'V0' are read from the frozen CSVs in baseline/data/; 'V1-merge-only' and 'V2' are derived
    from the frozen V0 file with `derive`. Factor columns start with 'F'; metadata: site, rank, category,
    outlier_flag, rule_exception_flag (and paper_cluster for V0-derived frames).
    """
    d = config.DATA_DIR if data_dir is None else data_dir
    if variant == "V1":
        df = pd.read_csv(d / "baseline_V1.csv")
    elif variant in VARIANTS:
        v0 = pd.read_csv(d / "baseline_V0.csv")
        df = derive(v0, variant)
    else:
        raise ValueError(f"unknown variant {variant!r}; choose from {VARIANTS}")
    if drop_outliers:
        df = df[df["outlier_flag"] == 0].reset_index(drop=True)
    return df
