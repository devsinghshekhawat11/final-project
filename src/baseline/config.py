"""The ONE configuration point for the baseline.

Paths resolve from environment variables when set, otherwise relative to this repository:

    PASSKEYS_PROJECT_ROOT   project root (default: two levels above this file)
    PASSKEYS_RAW_DIR        authors' read-only Zenodo files (default: <root>/data/raw)
    PASSKEYS_BASELINE_DIR   frozen baseline folder (default: <root>/baseline)

Every other module asks this file for paths; nothing else hard-codes a location.
"""
from __future__ import annotations

import os
from pathlib import Path

SEED = 20260725  # same seed as Phase 1

PROJECT_ROOT = Path(os.environ.get("PASSKEYS_PROJECT_ROOT", Path(__file__).resolve().parents[2]))
RAW_DIR = Path(os.environ.get("PASSKEYS_RAW_DIR", PROJECT_ROOT / "data" / "raw"))
BASELINE_DIR = Path(os.environ.get("PASSKEYS_BASELINE_DIR", PROJECT_ROOT / "baseline"))
DATA_DIR = BASELINE_DIR / "data"
ASSETS_DIR = BASELINE_DIR / "paper_assets"
WORK_DIR = BASELINE_DIR / "work"  # machine-readable intermediate results of the Phase-2 scripts

ZENODO_RECORD = "20709272"
ZENODO_DOI = "10.5281/zenodo.20709272"
ZENODO_URL = "https://zenodo.org/records/20709272"
OUTLIER_SITES = ("LGTM", "Tailscale")
THEORETICAL_MAX_RMS = 2.0  # codes 1..3 -> largest possible per-factor difference is 2


def ensure_dirs():
    for d in (DATA_DIR, ASSETS_DIR, WORK_DIR):
        d.mkdir(parents=True, exist_ok=True)
