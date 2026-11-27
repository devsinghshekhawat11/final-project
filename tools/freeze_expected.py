"""ONE-TIME freeze of the regression-test expectations (tests/fixtures/baseline_expected.json).

Run manually, only when a baseline change is deliberate and documented in DECISIONS.md:

    python tools/freeze_expected.py

run_all.py never calls this script, so the tests compare every new run against the frozen values.
"""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from baseline import cluster_validation, distance_summary, load_baseline, per_factor_consistency, rms_distance  # noqa: E402
from baseline import config  # noqa: E402


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


df = load_baseline("V1")
D = rms_distance(df, "theoretical")
st = distance_summary(D)
res = cluster_validation(D, n_boot=0, n_perm=0)
pk = res["per_k"].set_index("k")
pf = per_factor_consistency(df)
exp = {
    "V1_rms_theoretical_mean": round(st["mean"], 3),
    "V1_rms_theoretical_median": round(st["median"], 3),
    "V1_silhouette_k3": round(float(pk.loc[3, "silhouette"]), 3),
    "V1_selected_k": int(res["selected_k"]),
    "V1_silhouette_selected_k": round(float(pk.loc[res["selected_k"], "silhouette"]), 3),
    "V1_agreement": {r.factor: round(float(r.agreement), 3) for r in pf.itertuples()},
    "sha256": {p.name: sha(p) for p in (config.DATA_DIR / "baseline_V0.csv", config.DATA_DIR / "baseline_V1.csv",
                                         config.DATA_DIR / "rule_exceptions.csv")},
}
out = ROOT / "tests" / "fixtures" / "baseline_expected.json"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(exp, indent=2), encoding="utf-8")
print(json.dumps({k: v for k, v in exp.items() if k != "V1_agreement"}, indent=2))
