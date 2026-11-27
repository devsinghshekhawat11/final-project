"""Single entry point: regenerates every derived file, table, figure and report from data/raw/,
then runs the regression tests and exits non-zero if any test fails.

    python run_all.py

Environments (see README-reanalysis.md):
    .venv          analysis environment, pinned in requirements-lock.txt (run this script with it)
    .venv_authors  only the authors' requirements, pinned in requirements-authors-lock.txt (used by Task 1a)

data/raw/ is never written to. Outputs in data/derived/, tables/, figures/, reports/, build/ and the
generated parts of baseline/ are deleted first so the run starts from a clean state. Hand-written files
(DECISIONS.md, FINDINGS.md, README-reanalysis.md) and the frozen test expectations are not touched.
"""
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

for d in ("data/derived", "tables", "figures", "reports", "build", "baseline/data", "baseline/work",
          "baseline/paper_assets", "variation"):
    p = ROOT / d
    if p.exists():
        shutil.rmtree(p)
    p.mkdir(parents=True)
for f in ("DATA_DICTIONARY.md", "DEVIATIONS.md", "BASELINE_METHODS.md", "BASELINE_RESULTS.md", "AUTHOR_QUERIES.md",
          "CHECKSUMS.txt"):
    (ROOT / "baseline" / f).unlink(missing_ok=True)

import step0_inventory, task1_reproduce, task2_redundancy, task3_metric, task4_clustering  # noqa: E402
import phase2_build, phase2_sensitivity, phase2_assets, phase2_writeups  # noqa: E402
import phase3_variation  # noqa: E402

t0 = time.time()
for mod in (step0_inventory, task1_reproduce, task2_redundancy, task3_metric, task4_clustering,  # Phase 1
            phase2_build, phase2_sensitivity, phase2_assets, phase2_writeups,                    # Phase 2
            phase3_variation):                                                                    # Phase 3
    t = time.time()
    mod.main()
    print(f"  {mod.__name__}: {time.time() - t:.1f}s", flush=True)
print(f"pipeline done in {time.time() - t0:.1f}s; running regression tests ...", flush=True)

try:  # paper PDF (needs Microsoft Edge; skipped with a message if absent)
    import paper_build
    paper_build.main()
except Exception as exc:  # the paper is a by-product; never block the tests on it
    print(f"  paper_build skipped: {exc}")

rc = subprocess.call([sys.executable, "-m", "pytest", "-q", str(ROOT / "tests")], cwd=ROOT)
if rc != 0:
    print("\n" + "!" * 70 + f"\nREGRESSION TESTS FAILED (pytest exit code {rc}). The baseline is NOT valid.\n" + "!" * 70)
    sys.exit(rc)
print("all regression tests passed")
