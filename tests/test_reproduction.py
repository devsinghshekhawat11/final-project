"""The authors' published pipeline reproduces from data/raw."""
import importlib.util

import numpy as np
import pandas as pd

from baseline import config, cut, link, pct_half_up, read_raw, rms_distance

PAPER_T2 = [90, 36, 43, 51, 93, 25, 7, 97, 82, 82, 3, 95, 30, 80, 47, 53, 84, 42, 98, 96, 96, 63, 93, 97, 23, 30, 69, 91]
SELECTIVE = {"PayPal", "Target", "Best Buy", "Pixiv", "Shop", "Konami", "Sumup", "Money Forward", "Cash App", "Link",
             "Lnk", "Free Tax USA", "Webull", "Syncfusion", "Marshmallow", "Marketcircle", "Lowes", "Nintendo",
             "Binance", "OneLog"}


def _authors_module():
    spec = importlib.util.spec_from_file_location("authors_euclid", config.RAW_DIR / "euclidean-distance.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)  # defines functions only; nothing is written
    return mod


def test_authors_distance_bit_identical():
    raw = read_raw()
    X = raw[[c for c in raw.columns if c.startswith("F")]].to_numpy()
    mod = _authors_module()
    raw_auth, norm_df = mod.adjusted_euclidean_distances_matrix_and_dataframe(raw["site"].to_numpy(), X)
    assert np.array_equal(rms_distance(X, "none"), raw_auth)
    assert np.array_equal(rms_distance(X, "observed_max"), norm_df.to_numpy())


def test_paper_partition_89_20_2_on_v0(v0):
    lab = cut(link(rms_distance(v0, "observed_max"), "average"), 3)
    sizes = sorted(pd.Series(lab).value_counts().tolist(), reverse=True)
    assert sizes == [89, 20, 2]
    s = pd.Series(lab, index=v0["site"])
    sel_label = s.value_counts().index[1]
    assert set(s[s == sel_label].index) == SELECTIVE
    assert set(s[s == s.value_counts().index[2]].index) == {"LGTM", "Tailscale"}
    # identical to the label stored in analyze.xlsx
    assert pd.crosstab(lab, v0["paper_cluster"]).gt(0).sum().eq(1).all()


def test_table2_all_28_values_match_paper(v0):
    fac = [c for c in v0.columns if c.startswith("F")]
    got = [pct_half_up(int(v0[f].isin([2, 3]).sum()), int((v0[f] != 0).sum())) for f in fac]
    assert got == PAPER_T2
