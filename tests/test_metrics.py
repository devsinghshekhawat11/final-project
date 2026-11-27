"""Unit tests of the metric functions and the scaling invariance of the clustering."""
import numpy as np
import pandas as pd
import pytest

from baseline import (cluster_validation, cut, gower_matrix, implementation_rates, link, pct_half_even, pct_half_up,
                      per_factor_consistency, rms_distance)


def test_paper_worked_example():
    # Ramat et al., Sec. 3.5: A=[0,2,3], B=[1,2,2], C=[2,1,1] -> 0.71, 1.58, 1.00
    D = rms_distance(np.array([[0, 2, 3], [1, 2, 2], [2, 1, 1]]), "none")
    assert round(D[0, 1], 2) == 0.71 and round(D[0, 2], 2) == 1.58 and round(D[1, 2], 2) == 1.00


def test_gower_toy():
    G = gower_matrix(np.array([[1, 3, 0], [3, 3, 2], [1, 1, 1]]))
    assert G[0, 1] == pytest.approx((1 + 0) / 2)        # third factor N/A for site 0
    assert G[1, 2] == pytest.approx((1 + 1 + 0.5) / 3)


def test_rounding_rules():
    assert pct_half_up(1, 8) == 13 and pct_half_even(1, 8) == 12   # 12.5 tie
    assert pct_half_up(3, 8) == 38 and pct_half_even(3, 8) == 38   # 37.5 tie
    assert pct_half_up(44, 89) == 49                               # 49.44 (paper printed 50 via ceil)
    assert pct_half_up(0, 0) is None


def test_per_factor_consistency_toy():
    df = pd.DataFrame({"F01": [3, 3, 1, 0], "F02": [2, 2, 2, 2]})
    pf = per_factor_consistency(df).set_index("factor")
    assert pf.loc["F01", "agreement"] == pytest.approx(2 / 6)      # pairs among 3 applicable: one agrees
    assert pf.loc["F01", "na"] == 1 and pf.loc["F02", "entropy"] == pytest.approx(0.0)


def test_implementation_rates_undefined_and_separate():
    df = pd.DataFrame({"F01": [0, 0], "F02": [3, 1], "g": ["a", "b"]})
    r = implementation_rates(df).set_index("factor")
    assert pd.isna(r.loc["F01", "rate_full_plus_partial"])
    assert r.loc["F02", "full"] == 1 and r.loc["F02", "rate_full_plus_partial"] == 50


def test_scalings_give_identical_linkage_and_partitions(v1):
    Dt, Dm = rms_distance(v1, "theoretical"), rms_distance(v1, "observed_max")
    factor = np.nanmax(rms_distance(v1, "none")) / 2.0
    Zt, Zm = link(Dt, "average"), link(Dm, "average")
    assert np.array_equal(Zt[:, [0, 1, 3]], Zm[:, [0, 1, 3]])          # same merges, same sizes
    assert np.allclose(Zt[:, 2], Zm[:, 2] * factor)                     # heights differ by the constant
    for k in range(2, 11):
        assert np.array_equal(cut(Zt, k), cut(Zm, k))


def test_cluster_validation_runs_small():
    rng = np.random.default_rng(0)
    X = rng.integers(1, 4, size=(30, 6))
    res = cluster_validation(rms_distance(X), k_range=range(2, 5), n_boot=5, n_perm=5, data=X, dist_fn=rms_distance)
    assert set(res) >= {"per_k", "selected_k", "cophenetic", "ari", "bootstrap", "null"}
    assert 0 < res["null"]["p_max_over_k"] <= 1
