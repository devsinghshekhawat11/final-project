"""Frozen baseline values (to 3 decimals). Expectations live in tests/fixtures/baseline_expected.json and
are only re-frozen deliberately with tools/freeze_expected.py."""
from baseline import cluster_validation, distance_summary, per_factor_consistency, rms_distance


def test_v1_mean_median(v1, expected):
    st = distance_summary(rms_distance(v1, "theoretical"))
    assert round(st["mean"], 3) == expected["V1_rms_theoretical_mean"]
    assert round(st["median"], 3) == expected["V1_rms_theoretical_median"]


def test_v1_silhouettes(v1, expected):
    res = cluster_validation(rms_distance(v1, "theoretical"), n_boot=0, n_perm=0)
    pk = res["per_k"].set_index("k")
    assert round(float(pk.loc[3, "silhouette"]), 3) == expected["V1_silhouette_k3"]
    assert res["selected_k"] == expected["V1_selected_k"]
    assert round(float(pk.loc[res["selected_k"], "silhouette"]), 3) == expected["V1_silhouette_selected_k"]


def test_v1_agreement_all_27(v1, expected):
    pf = per_factor_consistency(v1)
    got = {r.factor: round(float(r.agreement), 3) for r in pf.itertuples()}
    assert len(got) == 27
    assert got == expected["V1_agreement"]
