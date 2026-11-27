"""Frozen baseline for follow-up work on Ramat et al., 'Passkeys in the Wild' (SOUPS 2026).

Usage (from a script that has `src/` on sys.path):

    from baseline import load_baseline, rms_distance, per_factor_consistency, cluster_validation
    df = load_baseline("V1")
    D = rms_distance(df)                       # authors' RMS distance / 2
    res = cluster_validation(D, data=df[[c for c in df if c.startswith("F")]].to_numpy(),
                             dist_fn=rms_distance)
"""
from . import config
from .data import derive, load_baseline, read_raw, rule_exception_cells
from .factors import IDS, MERGED, NAME, PATTERN, STAGE, STAGE_ORDER, label
from .metrics import (distance_summary, gower_matrix, implementation_rates, mean_distance_null, mode_sensitivity,
                      per_factor_consistency, rms_distance, upper)
from .rounding import fmt_rate, is_tie, pct_half_even, pct_half_up
from .validation import cluster_validation, cut, link, relabel_by_size, silhouette

__all__ = ["config", "load_baseline", "derive", "read_raw", "rule_exception_cells", "rms_distance", "gower_matrix",
           "per_factor_consistency", "implementation_rates", "cluster_validation", "distance_summary",
           "mode_sensitivity", "mean_distance_null", "upper", "pct_half_up", "pct_half_even", "is_tie", "fmt_rate",
           "link", "cut", "silhouette", "relabel_by_size", "IDS", "MERGED", "NAME", "PATTERN", "STAGE",
           "STAGE_ORDER", "label"]
