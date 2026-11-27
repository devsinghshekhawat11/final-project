import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


@pytest.fixture(scope="session")
def expected():
    return json.loads((ROOT / "tests" / "fixtures" / "baseline_expected.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="session")
def v0():
    from baseline import load_baseline
    return load_baseline("V0")


@pytest.fixture(scope="session")
def v1():
    from baseline import load_baseline
    return load_baseline("V1")
