"""Task 1: reproduce the authors' pipeline and the paper's numbers."""
from __future__ import annotations

import importlib.util
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

from baseline.rounding import pct_half_up  # exact round-half-up on integer counts

from common import (FACTOR_IDS, PAPER_EXPERIMENTAL, PAPER_SELECTIVE, PAPER_STATS, PAPER_T2, PAPER_T3,
                    PAPER_T3_AVG, RAW, ROOT, TAB, cut, hclust, load_raw, md_table, paper_metric,
                    relabel_by_size, rms_distance, site_list, summary_stats, upper, write_report)

RUN = ROOT / "build" / "authors_run"
SHIM = ROOT / "build" / "click_shim"
SCRIPTS = ["implementation-rates.py", "cluster-analysis.py", "euclidean-distance.py"]
OUTPUTS = ["implementation-rates.xlsx", "cluster-analysis-results.xlsx", "website_clusters.xlsx",
           "dendrogram.png", "heatmap.pdf", "euclidean_distances.pdf"]


def fresh_run_dir(d: Path):
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    for f in ["analyze.xlsx"] + SCRIPTS:
        shutil.copy(RAW / f, d / f)
        os.chmod(d / f, 0o644)


AUTHORS_PY = ROOT / ".venv_authors" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")


def authors_python():
    """Interpreter for 1a: a venv built ONLY from the authors' requirements.txt if present, else this one."""
    return str(AUTHORS_PY) if AUTHORS_PY.exists() else sys.executable


def run_scripts(d: Path, extra_path: Path | None):
    env = dict(os.environ, MPLBACKEND="Agg")
    if extra_path:
        env["PYTHONPATH"] = str(extra_path)
    else:
        env.pop("PYTHONPATH", None)
    res = []
    for s in SCRIPTS:
        p = subprocess.run([authors_python(), s], cwd=d, env=env, capture_output=True, text=True, timeout=900)
        err = p.stderr.strip().splitlines()
        res.append({"script": s, "exit_code": p.returncode, "stdout": p.stdout.strip().replace("\n", " / "),
                    "last_stderr_line": err[-1] if err else ""})
    return pd.DataFrame(res)


def authors_stats_via_their_code(d: Path):
    """Import euclidean-distance.py from the run copy (file unchanged) and call its own functions.
    The mean/median/mode are only drawn as legend labels, so we capture plt.axvline's labels."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cwd = os.getcwd()
    os.chdir(d)
    try:
        spec = importlib.util.spec_from_file_location("authors_euclid", d / "euclidean-distance.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        websites, factors = mod.load_data()
        raw, dist_df = mod.adjusted_euclidean_distances_matrix_and_dataframe(websites, factors)
        captured = {}
        orig = plt.axvline

        def spy(x, *a, **k):
            captured[k.get("label", "").split(":")[0]] = float(np.asarray(x).ravel()[0])
            return orig(x, *a, **k)

        plt.axvline = spy
        orig_save = plt.savefig
        plt.savefig = lambda *a, **k: None
        try:
            mod.similarity_measurements(dist_df)
        finally:
            plt.axvline, plt.savefig = orig, orig_save
            plt.close("all")
    finally:
        os.chdir(cwd)
    return raw, dist_df, captured


def mode_sensitivity(v: np.ndarray) -> pd.DataFrame:
    rows = []
    vals, cnt = np.unique(v, return_counts=True)
    top = np.argsort(cnt)[::-1][:3]
    rows.append({"method": "exact float values (authors' stats.mode)", "mode": vals[top[0]],
                 "count_at_mode": int(cnt[top[0]]),
                 "note": "runner-up values: " + ", ".join(f"{vals[i]:.4f} (n={cnt[i]})" for i in top[1:])})
    for dec in (3, 2, 1):
        s = pd.Series(np.round(v, dec)).value_counts()
        rows.append({"method": f"round to {dec} decimals", "mode": s.index[0], "count_at_mode": int(s.iloc[0]),
                     "note": f"2nd: {s.index[1]} (n={s.iloc[1]})"})
    for w in (0.005, 0.01, 0.02, 0.025, 0.05, 0.1):
        edges = np.arange(0, 1 + w + 1e-12, w)
        h, e = np.histogram(v, bins=edges)
        i = h.argmax()
        rows.append({"method": f"histogram, bin width {w}", "mode": (e[i] + e[i + 1]) / 2,
                     "count_at_mode": int(h[i]), "note": f"modal bin [{e[i]:.3f}, {e[i + 1]:.3f})"})
    h, e = np.histogram(v, bins=20)
    i = h.argmax()
    rows.append({"method": "histogram, 20 bins over [min,max] (authors' figure)", "mode": (e[i] + e[i + 1]) / 2,
                 "count_at_mode": int(h[i]), "note": f"modal bin [{e[i]:.3f}, {e[i + 1]:.3f})"})
    return pd.DataFrame(rows)


def rates(X: pd.DataFrame):
    full, part, non, na = ((X == k).sum() for k in (3, 2, 1, 0))
    den = full + part + non
    return (full + part) / den.replace(0, np.nan) * 100, den


def main():
    df = load_raw()
    X = df[FACTOR_IDS]
    lab = df["Cluster"].to_numpy()
    names = df["Websites"].to_numpy()
    rep = ["# 01 — Reproduction", ""]

    # ---------------------------------------------------------------- 1a
    chk = subprocess.run([authors_python(), "-c", "import click"], capture_output=True)
    click_present = chk.returncode == 0
    frz = subprocess.run([authors_python(), "-m", "pip", "freeze"], capture_output=True, text=True).stdout.split()
    fresh_run_dir(RUN)
    r_clean = run_scripts(RUN, None)
    r_clean.to_csv(TAB / "t1a_authors_scripts_clean_env.csv", index=False)
    # second pass: provide an empty stub module named `click` (the import is unused) without editing their file
    SHIM.mkdir(parents=True, exist_ok=True)
    (SHIM / "click.py").write_text("def group(*a, **k):\n    pass\n")
    fresh_run_dir(RUN)
    r_shim = run_scripts(RUN, SHIM)
    r_shim.to_csv(TAB / "t1a_authors_scripts_with_click_stub.csv", index=False)

    comp = []
    for f in ["implementation-rates.xlsx", "cluster-analysis-results.xlsx"]:
        a = pd.read_excel(RAW / f)
        b = pd.read_excel(RUN / f) if (RUN / f).exists() else None
        comp.append({"output": f, "regenerated": b is not None,
                     "identical_to_published": bool(b is not None and a.equals(b))})
    wa = pd.read_excel(RAW / "website_clusters.xlsx")
    wb = pd.read_excel(RUN / "website_clusters.xlsx") if (RUN / "website_clusters.xlsx").exists() else None
    same_part = None
    if wb is not None:
        m = wa.merge(wb, on="Website")
        same_part = adjusted_rand_score(m["Cluster_x"], m["Cluster_y"]) == 1.0
        comp.append({"output": "website_clusters.xlsx", "regenerated": True,
                     "identical_to_published": bool(wa.equals(wb)) or f"same partition: {same_part}"})
    for f in ["dendrogram.png", "heatmap.pdf", "euclidean_distances.pdf"]:
        comp.append({"output": f, "regenerated": (RUN / f).exists(),
                     "identical_to_published": "binary figure; not byte-compared (fonts/timestamps)"})
    comp = pd.DataFrame(comp)

    rep += ["## 1a. Authors' scripts, unchanged", "",
            f"Interpreter for 1a: `{Path(authors_python()).relative_to(ROOT) if authors_python() != sys.executable else sys.executable}` "
            f"({'a venv built only from the authors requirements.txt' if authors_python() != sys.executable else 'WARNING: authors-only venv not found; analysis venv used'}). "
            f"Installed there: {', '.join(frz)}. `click` importable: {click_present}. Each script was run from a fresh copy of `analyze.xlsx` + the "
            "script in `build/authors_run/`, so the read-only originals are never overwritten.", "",
            "**Run 1, clean environment built from their requirements.txt:**", "", md_table(r_clean), "",
            "**Run 2, same, plus a 2-line stub module named `click` on PYTHONPATH** (their file is not edited; "
            "the import is unused, so a stub is enough):", "", md_table(r_shim), "",
            "Regenerated outputs vs the published Zenodo outputs:", "", md_table(comp), ""]

    # ---------------------------------------------------------------- 1b
    raw_auth, dist_df_auth, cap = authors_stats_via_their_code(RUN)
    D_raw = rms_distance(X.to_numpy())
    D = paper_metric(X.to_numpy())
    maxdiff = float(np.nanmax(np.abs(D - dist_df_auth.to_numpy())))
    Z = hclust(D, "average")
    my3 = cut(Z, 3)
    ari_paper = adjusted_rand_score(lab, my3)
    ari_auth = adjusted_rand_score(wa.set_index("Website").loc[names, "Cluster"], my3)
    my3s = relabel_by_size(my3)
    pd.DataFrame(D, index=names, columns=names).to_csv(TAB / "t1b_paper_metric_distance_matrix.csv")
    mx = np.nanmax(D_raw)
    iu = np.argwhere(np.triu(D_raw == mx, 1))
    max_pairs = [(names[i], names[j]) for i, j in iu]
    rep += ["## 1b. Independent re-implementation", "",
            "Re-implemented from the paper's description (vectorised integer arithmetic, `src/common.py::rms_distance`), "
            "divided by the matrix maximum, average linkage (`scipy`), `fcluster(maxclust=3)`.", "",
            f"- Max |my distance − authors' function| over all 111² cells: **{maxdiff:.2e}** (bit-identical: {maxdiff == 0}).",
            f"- Raw (un-normalised) maximum RMS distance = {mx:.6f} = sqrt({mx ** 2:.4f}); it is set by "
            f"{len(max_pairs)} pair(s): {max_pairs}.",
            f"- ARI(my k=3, analyze.xlsx `Cluster`) = **{ari_paper:.3f}**; ARI(my k=3, authors' website_clusters.xlsx) = "
            f"**{ari_auth:.3f}**.",
            f"- My cluster sizes (by size): { {int(k): int(v) for k, v in pd.Series(my3s).value_counts().sort_index().items()} }.", ""]

    # ---------------------------------------------------------------- 1c: clusters
    mine_sel = set(names[my3s == 2])
    mine_exp = set(names[my3s == 3])
    rep += ["## 1c. Cluster sizes and membership", "",
            f"- Selective (paper list, n=20) == my 2nd-largest cluster: **{mine_sel == set(PAPER_SELECTIVE)}**; "
            f"Experimental == my smallest cluster: **{mine_exp == set(PAPER_EXPERIMENTAL)}**.",
            f"- Membership differences: {sorted(mine_sel ^ set(PAPER_SELECTIVE)) or 'none'}; "
            f"{sorted(mine_exp ^ set(PAPER_EXPERIMENTAL)) or 'none'}.", ""]

    # ---------------------------------------------------------------- 1c: Table 2
    r_all, den_all = rates(X)
    t2_pub = pd.read_excel(RAW / "implementation-rates.xlsx")
    t2_run = pd.read_excel(RUN / "implementation-rates.xlsx")
    t2 = pd.DataFrame({"factor": FACTOR_IDS, "paper": [PAPER_T2[f] for f in FACTOR_IDS],
                       "their_script": t2_run["Implementation Rate (%)"].to_numpy(),
                       "published_xlsx": t2_pub["Implementation Rate (%)"].to_numpy(),
                       "exact_pct": r_all.to_numpy(), "mine_round_half_up": [pct_half_up(int(X[f].isin([2, 3]).sum()), int((X[f] != 0).sum())) for f in FACTOR_IDS],
                       "denominator": den_all.to_numpy()})
    # what Table 3 implies for the overall rate (weighted by applicable n per cluster, using ceil'd cluster rates)
    implied = []
    for f in FACTOR_IDS:
        num, den = 0.0, 0
        for c in (1, 2, 3):
            g = X.loc[lab == c, f]
            n_app = int((g != 0).sum())
            num += PAPER_T3[f][c - 1] / 100 * n_app
            den += n_app
        implied.append(num / den * 100)
    t2["implied_by_table3"] = np.round(implied, 1)
    t2.to_csv(TAB / "t1c_table2.csv", index=False)

    # ---------------------------------------------------------------- 1c: Table 3
    t3_pub = pd.read_excel(RAW / "cluster-analysis-results.xlsx")
    t3_run = pd.read_excel(RUN / "cluster-analysis-results.xlsx") if (RUN / "cluster-analysis-results.xlsx").exists() else t3_pub
    rows = []
    for c in (1, 2, 3):
        rc, dc = rates(X.loc[lab == c])
        for i, f in enumerate(FACTOR_IDS):
            ex = rc[f]
            g = X.loc[lab == c, f]
            hu = pct_half_up(int(g.isin([2, 3]).sum()), int((g != 0).sum()))
            rows.append({"cluster": c, "factor": f, "paper": PAPER_T3[f][c - 1],
                         "their_script": int(t3_run.iloc[i][f"Cluster {c} %"]),
                         "exact_pct": ex, "n_applicable": int(dc[f]),
                         "ceil": 0 if np.isnan(ex) else math.ceil(ex),
                         "round_half_up": 0 if hu is None else hu})
    t3 = pd.DataFrame(rows)
    t3.to_csv(TAB / "t1c_table3.csv", index=False)
    # average row: try candidate definitions
    avg_rows = []
    for c in (1, 2, 3):
        s = t3[t3.cluster == c]
        cands = {"mean of ceil'd script values (all 28)": s["their_script"].mean(),
                 "mean of exact rates (defined factors only)": s["exact_pct"].mean(),
                 "mean of exact rates, undefined=0": s["exact_pct"].fillna(0).mean(),
                 "mean of paper's printed values": s["paper"].mean()}
        for k, v in cands.items():
            avg_rows.append({"cluster": c, "definition": k, "value": v, "paper": PAPER_T3_AVG[c - 1]})
    avg = pd.DataFrame(avg_rows)
    avg.to_csv(TAB / "t1c_table3_average_row.csv", index=False)

    # ---------------------------------------------------------------- 1c: summary stats
    v = upper(D)
    st = summary_stats(D)
    ms = mode_sensitivity(v)
    ms.to_csv(TAB / "t1c_mode_sensitivity.csv", index=False)

    # ---------------------------------------------------------------- 1d discrepancy table
    disc = []

    def add(metric, paper, script, mine, cause):
        ok = (paper == mine) if not isinstance(paper, float) else abs(paper - mine) < 0.005
        disc.append({"metric": metric, "paper": paper, "their_script": script, "mine": mine,
                     "match": "yes" if ok else "NO", "likely_cause": "" if ok else cause})

    for _, r in t2.iterrows():
        cause = ""
        if r.paper != r.mine_round_half_up:
            cause = (f"paper typo / transcription (script gives {r.their_script}; exact {r.exact_pct:.2f}%)"
                     if r.their_script == r.mine_round_half_up else
                     f"rounding: exact {r.exact_pct:.2f}%, script uses round-half-even")
        add(f"T2 {r.factor}", int(r.paper), int(r.their_script), int(r.mine_round_half_up), cause)
    for _, r in t3.iterrows():
        mine = int(r.round_half_up)
        cause = ""
        if r.paper != mine:
            if r.paper == r.ceil:
                cause = f"script rounds UP (math.ceil): exact {r.exact_pct:.2f}% of n={r.n_applicable}"
            elif np.isnan(r.exact_pct):
                cause = "all N/A in cluster: script prints 0 instead of 'undefined'"
            else:
                cause = f"unexplained: exact {r.exact_pct:.2f}%, ceil {r.ceil}"
        if np.isnan(r.exact_pct) and r.paper == 0:
            cause = "all sites N/A in this cluster; 0 is printed but the rate is undefined"
            disc.append({"metric": f"T3 C{r.cluster} {r.factor}", "paper": int(r.paper), "their_script": int(r.their_script),
                         "mine": "undefined", "match": "NO (undefined)", "likely_cause": cause})
            continue
        add(f"T3 C{r.cluster} {r.factor}", int(r.paper), int(r.their_script), mine, cause)
    for c in (1, 2, 3):
        s = avg[(avg.cluster == c)]
        mine = s[s.definition == "mean of exact rates (defined factors only)"]["value"].iloc[0]
        scr = s[s.definition == "mean of ceil'd script values (all 28)"]["value"].iloc[0]
        ok = round(scr) == PAPER_T3_AVG[c - 1]
        disc.append({"metric": f"T3 average C{c}", "paper": PAPER_T3_AVG[c - 1], "their_script": round(scr, 2),
                     "mine": round(mine, 2),
                     "match": ("yes (paper = mean of ceil'd script values)" if abs(mine - scr) < 0.5 and ok else
                               "paper reproduces script, NOT the true mean") if ok else "NO",
                     "likely_cause": "no script computes the average row; paper = mean of the 28 ceil'd values "
                                     "with undefined (all-N/A) cells counted as 0" +
                                     (f"; true mean over defined factors = {mine:.1f}" if abs(mine - scr) >= 0.5 else "")})
    for k in ("mean", "median"):
        add(f"distance {k}", PAPER_STATS[k], round(cap.get(k.capitalize(), np.nan), 4), round(st[k], 4), "rounding")
    add("distance mode", PAPER_STATS["mode"], round(cap.get("Mode", np.nan), 4), round(st["mode_exact"], 4),
        "mode depends on binning; see mode-sensitivity table")
    sizes = dict(pd.Series(my3s).value_counts().sort_index())
    for c, n in zip((1, 2, 3), (89, 20, 2)):
        add(f"cluster {c} size", n, int((wa.Cluster.value_counts().sort_values(ascending=False)).iloc[c - 1]),
            int(sizes[c]), "")
    disc = pd.DataFrame(disc)
    # fix 'match' for distance stats: compare at 2 decimals as printed
    for k, key in (("distance mean", "mean"), ("distance median", "median"), ("distance mode", "mode_exact")):
        i = disc.index[disc.metric == k][0]
        disc.loc[i, "match"] = "yes" if round(st[key], 2) == PAPER_STATS[key.split("_")[0]] else "NO"
        disc.loc[i, "likely_cause"] = "" if disc.loc[i, "match"] == "yes" else disc.loc[i, "likely_cause"]
    disc.to_csv(TAB / "t1d_discrepancy_table.csv", index=False)

    n_t2 = (disc.metric.str.startswith("T2") & (disc.match != "yes")).sum()
    n_t3 = (disc.metric.str.startswith("T3 C") & (disc.match != "yes")).sum()
    rep += ["## 1c. Table 2 (overall implementation rate)", "",
            "`exact_pct` = (full+partial)/(111−N/A)·100; `implied_by_table3` = Table 3's printed cluster rates "
            "weighted by each cluster's applicable n.", "",
            md_table(t2, floatfmt="{:.2f}"), "",
            "## 1c. Table 3 (per-cluster rate) — cells where the paper differs from round-to-nearest", "",
            md_table(t3[t3.paper != t3.round_half_up], floatfmt="{:.2f}"), "",
            "Table 3 average row — candidate definitions:", "", md_table(avg, floatfmt="{:.2f}"), "",
            "## 1c. Distance summary statistics", "",
            f"Mine (paper metric): mean **{st['mean']:.4f}**, median **{st['median']:.4f}**, exact-value mode "
            f"**{st['mode_exact']:.4f}**; min {st['min']:.4f}, max {st['max']:.4f}, SD {st['sd']:.4f}. "
            f"Captured from the authors' own `similarity_measurements`: {cap}.", "",
            "Mode sensitivity to binning:", "", md_table(ms, floatfmt="{:.4f}"), "",
            "## 1d. Discrepancy table (mismatches only; full table in `tables/t1d_discrepancy_table.csv`)", "",
            md_table(disc[disc.match != "yes"], floatfmt="{:.4f}"), "",
            f"Totals: {len(disc)} checked values; Table 2 mismatches: {n_t2}; Table 3 cell mismatches: {n_t3}.", ""]
    rep.append(INTERPRETATION)
    write_report("01_reproduction.md", "\n".join(rep))
    print("task1 done")
    return {"D": D, "Z": Z, "labels_mine": my3s, "stats": st}


INTERPRETATION = """## Interpretation (analyst notes)

See `FINDINGS.md` §3 for the narrative summary. Points worth stating here:

- The authors' distance function is implemented exactly as the paper describes; my independent version is
  bit-identical, and average linkage at k=3 reproduces the published partition exactly (89/20/2, same members).
- `cluster-analysis.py` does not run from a clean environment built from `requirements.txt` (unused
  `from click import group`). With a stub it runs and regenerates the published workbook exactly.
- Table 3 uses `math.ceil`, not rounding. Every Table 3 cell that looks "impossible" (e.g. 50% of 89)
  is a ceiling of the exact rate. Where a whole cluster is N/A, a rate of 0% is printed, but the true
  value is undefined. The authors' Table 2 script uses Python round() (round-half-even on a float); our
  values use exact round-half-up on integer counts. No rate in Tables 2-3 is an exact .5 tie, so both rules
  give identical integers (baseline/work/p1_rounding_check.csv).
- The reported mode (0.55) is the most frequent *exact* distance value. It is fragile: it changes with
  any reasonable binning (see the mode-sensitivity table).
"""

if __name__ == "__main__":
    main()
