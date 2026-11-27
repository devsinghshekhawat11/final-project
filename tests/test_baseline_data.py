"""The frozen baseline dataset."""
import hashlib

import pandas as pd

from baseline import config, derive, load_baseline, read_raw, rule_exception_cells


def test_f09_identical_to_f10_on_all_111(v0):
    assert len(v0) == 111
    assert (v0["F09"] == v0["F10"]).sum() == 111


def test_v1_has_27_factors(v1):
    fac = [c for c in v1.columns if c.startswith("F")]
    assert len(fac) == 27 and "F09_F10" in fac and "F09" not in fac and "F10" not in fac


def test_recode_changes_exactly_the_f20_f21_partials(v0, v1):
    changed = int((v0["F20"] != v1["F20"]).sum() + (v0["F21"] != v1["F21"]).sum())
    assert changed == int((v0["F20"] == 2).sum() + (v0["F21"] == 2).sum()) == 35
    assert set(v1["F20"].unique()) <= {1, 3} and set(v1["F21"].unique()) <= {1, 3}


def test_other_factors_and_na_unchanged(v0, v1):
    for f in [c for c in v1.columns if c.startswith("F") and c not in ("F09_F10", "F20", "F21")]:
        assert (v0[f] == v1[f]).all(), f


def test_frozen_v1_equals_derivation_from_raw(v1):
    raw = read_raw().drop(columns=["url", "paper_cluster"])
    d = derive(raw, "V1")
    fac = [c for c in d.columns if c.startswith("F")]
    pd.testing.assert_frame_equal(d[["site"] + fac].reset_index(drop=True), v1[["site"] + fac], check_dtype=False)


def test_rule_exceptions_11_cells_6_sites(v1):
    exc = rule_exception_cells(read_raw())
    assert len(exc) == 11
    assert set(exc["site"]) == {"Minter", "Crowdin", "Binance", "Cash App", "Lowes", "OneLog"}
    assert set(v1.loc[v1.rule_exception_flag == 1, "site"]) == set(exc["site"])


def test_variants_shapes():
    assert len([c for c in load_baseline("V1-merge-only").columns if c.startswith("F")]) == 27
    v2 = load_baseline("V2")
    v1 = load_baseline("V1")
    changed = sum(int((v1[f] != v2[f]).sum()) for f in v1.columns if f.startswith("F"))
    assert changed == 76  # Phase 1: 76 structural-N/A cells


def test_baseline_files_frozen(expected):
    for name, h in expected["sha256"].items():
        assert hashlib.sha256((config.DATA_DIR / name).read_bytes()).hexdigest() == h, name
