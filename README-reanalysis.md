# Re-analysis and frozen baseline: Ramat et al., "Passkeys in the Wild" (SOUPS 2026)

`README.md` in this folder is the authors' original README, left unchanged. This file describes the re-analysis.

## Layout

| path | content |
|---|---|
| `data/raw/` | read-only copies of the 12 files of Zenodo record 20709272 (CC BY 4.0) |
| `requirements.txt` | the authors' original, byte-identical to `data/raw/requirements.txt` |
| `requirements-lock.txt` | pinned analysis environment (`.venv`) |
| `requirements-authors-lock.txt` | pinned environment with only the authors' requirements (`.venv_authors`, used to run their scripts) |
| `src/` | Phase 1 modules (`step0_inventory`, `task1`–`task4`), Phase 2 modules (`phase2_*`) and the reusable `baseline` package |
| `src/baseline/` | `load_baseline`, `rms_distance`, `gower_matrix`, `per_factor_consistency`, `implementation_rates`, `cluster_validation`; paths come from `src/baseline/config.py` (overridable with `PASSKEYS_*` environment variables) |
| `baseline/` | **the frozen baseline**: `data/`, `DATA_DICTIONARY.md`, `DEVIATIONS.md`, `paper_assets/` (Tables B1–B6, Figures B1–B4), `BASELINE_METHODS.md`, `BASELINE_RESULTS.md`, `AUTHOR_QUERIES.md`, `CHECKSUMS.txt`, `work/` (machine-readable intermediate results) |
| `tests/` | pytest regression tests; frozen expectations in `tests/fixtures/baseline_expected.json` |
| `tools/freeze_expected.py` | re-freezes the test expectations (run only for a deliberate, documented change) |
| `reports/`, `tables/`, `figures/`, `FINDINGS.md` | Phase 1 audit |
| `DECISIONS.md` | every judgment call (Phase 1 and Phase 2) |

## Reproduce

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python -m pip install -r requirements-lock.txt
py -3 -m venv .venv_authors
.\.venv_authors\Scripts\python -m pip install -r requirements-authors-lock.txt
.\.venv\Scripts\python run_all.py
```

`run_all.py` regenerates everything (about 10–15 minutes, dominated by bootstrap and permutation runs) and
ends with `pytest`; it exits with a non-zero code if any regression test fails.

## Using the baseline in later analyses

```python
import sys; sys.path.insert(0, "src")
from baseline import load_baseline, rms_distance, per_factor_consistency, cluster_validation
df = load_baseline("V1")            # or "V0", "V1-merge-only", "V2"
D = rms_distance(df)                # authors' RMS distance / 2
```
