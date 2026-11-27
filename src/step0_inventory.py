"""Step 0: data inventory -> reports/00_inventory.md"""
from __future__ import annotations

import collections
import hashlib

import openpyxl
import pandas as pd

from common import (FACTOR_IDS, ID2NAME, PAPER_EXPERIMENTAL, PAPER_SELECTIVE, PATTERN, RAW, load_raw,
                    md_table, site_list, write_report)


def md5(p):
    return hashlib.md5(p.read_bytes()).hexdigest()


def main():
    out = ["# 00 — Data inventory", "",
           "Source: Zenodo record 20709272 (CC BY 4.0), downloaded via the Zenodo API into `data/raw/` "
           "(files set read-only). MD5 of each downloaded file was checked against the checksum published "
           "in the Zenodo API and against the copies already in the project root; all 12 matched "
           "(`data/raw_checksums.txt`).", "", "## Files", ""]
    rows = [{"file": p.name, "bytes": p.stat().st_size, "md5": md5(p)} for p in sorted(RAW.iterdir())]
    out.append(md_table(pd.DataFrame(rows)))

    out += ["", "## Workbooks (all sheets)", ""]
    for p in sorted(RAW.glob("*.xlsx")):
        wb = openpyxl.load_workbook(p, data_only=True)
        for ws in wb.worksheets:
            vals = list(ws.iter_rows(values_only=True))
            hdr = vals[0]
            out.append(f"- **{p.name} / {ws.title}**: {ws.max_row - 1} data rows x {ws.max_column} columns. "
                       f"Header: {', '.join(repr(str(h)) for h in hdr[:8])}{' …' if len(hdr) > 8 else ''}")
    out += ["", "Every workbook has exactly one sheet (`Sheet1`).", ""]

    df = load_raw()
    X = df[FACTOR_IDS]
    vc = collections.Counter(X.to_numpy().ravel().tolist())
    names = df["Websites"]
    dup = names[names.duplicated()].tolist()
    stripped_dup = names.str.strip().str.lower()[names.str.strip().str.lower().duplicated()].tolist()
    ws_names = [n for n in names if n != n.strip() or "  " in n]
    out += ["## analyze.xlsx — the coded data", "",
            f"- Rows = sites: **{len(df)}** (expected 111). Site identifier: column `Websites`.",
            "- Metadata columns: `Websites`, `Cluster` (the paper's cluster label, stored as data), `Ranking` "
            "(integer, presumably a traffic rank), `URL`, `Category` (13 categories).",
            f"- Factor columns: **{len(FACTOR_IDS)}** (expected 28), identified only by name (e.g. `'Promotion '`, "
            "most with a trailing space); there are no F-numbers in the file. Column order equals F01–F28 "
            "of the paper, which the code asserts. They are renamed F01–F28 internally.",
            f"- Cell values: {dict(sorted(vc.items()))}; all integers; all in {{0,1,2,3}}: "
            f"**{set(vc) <= {0, 1, 2, 3}}**. Blank cells: **{int(df.isna().sum().sum())}**.",
            f"- Duplicate site names: **{len(dup)}** (also {len(stripped_dup)} after case/whitespace folding). "
            f"Names with stray whitespace: {ws_names} (kept verbatim as IDs).",
            f"- Category counts: {dict(df['Category'].value_counts())}", ""]

    fac = pd.DataFrame({"id": FACTOR_IDS, "name": [ID2NAME[f] for f in FACTOR_IDS],
                        "pattern": [PATTERN[f] for f in FACTOR_IDS],
                        "N/A(0)": [(X[f] == 0).sum() for f in FACTOR_IDS],
                        "non(1)": [(X[f] == 1).sum() for f in FACTOR_IDS],
                        "partial(2)": [(X[f] == 2).sum() for f in FACTOR_IDS],
                        "full(3)": [(X[f] == 3).sum() for f in FACTOR_IDS]})
    out += ["### Per-factor value counts", "", md_table(fac), ""]
    no_partial = [f for f in FACTOR_IDS if (X[f] == 2).sum() == 0]
    out += [f"{len(no_partial)} of 28 factors never use the 'partial' code ({', '.join(no_partial)}), so for "
            "them the 4-level scale is effectively binary (+N/A).", ""]

    # cluster labels
    cl = df.set_index("Websites")["Cluster"]
    wc = pd.read_excel(RAW / "website_clusters.xlsx").set_index("Website")["Cluster"]
    sel = set(cl[cl == 2].index)
    exp = set(cl[cl == 3].index)
    out += ["## Cluster labels", "",
            "Cluster labels live in two places: (1) column `Cluster` of `analyze.xlsx` (1/2/3 = Standard/"
            "Selective/Experimental, sizes " + str(dict(cl.value_counts().sort_index())) + "), and (2) "
            "`website_clusters.xlsx` (output of `euclidean-distance.py`, `fcluster` labels, sizes "
            + str(dict(wc.value_counts().sort_index())) + ").", "",
            f"- analyze.xlsx Cluster 2 equals the paper's Selective list: **{sel == set(PAPER_SELECTIVE)}** "
            f"(n={len(sel)}).",
            f"- analyze.xlsx Cluster 3 equals {{Tailscale, LGTM}}: **{exp == set(PAPER_EXPERIMENTAL)}**.",
            "- Cross-tab analyze.xlsx `Cluster` vs website_clusters.xlsx `Cluster`: "
            + str(dict(collections.Counter(zip(cl, wc.reindex(cl.index))))) + ". The partitions are "
            "identical; only the label numbers differ (fcluster numbers clusters by tree order, so in "
            "website_clusters.xlsx Experimental = 1 and Standard = 3). Anyone joining the two files on the "
            "label number instead of the site name would mislabel 91 sites.", ""]

    # other xlsx
    ir = pd.read_excel(RAW / "implementation-rates.xlsx")
    ca = pd.read_excel(RAW / "cluster-analysis-results.xlsx")
    out += ["## Other workbooks", "",
            f"- `implementation-rates.xlsx` ({len(ir)} rows): per factor Full/Partial/Non/N-A counts, the "
            "denominator (= 111 − N/A) and `Implementation Rate (%)` = round((full+partial)/denominator·100). "
            "This is the source of Table 2.",
            f"- `cluster-analysis-results.xlsx` ({len(ca)} rows): per factor × cluster rate "
            "(columns `Cluster 1 %`, `Cluster 2 %`, `Cluster 3 %`, using the analyze.xlsx labels). Source of "
            "Table 3. It has no 'Average' row; Table 3's average row was computed elsewhere.",
            "- `dendrogram.png`, `heatmap.pdf`, `euclidean_distances.pdf`: figures written by "
            "`euclidean-distance.py`.", ""]

    out += ["## The authors' scripts — what they actually compute", "",
            "### implementation-rates.py",
            "- Reads `analyze.xlsx` from the working directory; factor columns = all columns except the 5 metadata.",
            "- For each factor: rate = (#3 + #2) / (#1 + #2 + #3), i.e. N/A excluded from the denominator. "
            "Rounded with `round(x*100, 0)` (Python/numpy round-half-to-even on the float).",
            "- Writes `implementation-rates.xlsx`. Matches the paper's description of Table 2.", "",
            "### cluster-analysis.py",
            "- **First line is `from click import group`. `click` is not in requirements.txt and is never used**; "
            "in a clean environment built from requirements.txt the script crashes with ModuleNotFoundError "
            "before doing anything.",
            "- Groups sites by the `Cluster` column *stored in analyze.xlsx* (it does not recompute clusters).",
            "- Rate per cluster = (#3 + #2)/(n − #N/A) like Table 2, **but rounded UP with `math.ceil`**, not "
            "rounded to nearest. This deviation is not described in the paper and explains several Table 3 "
            "entries (e.g. F03 Standard = 44/89 = 49.4% → 50).",
            "- If every site in a cluster is N/A for a factor it reports 0% (not 'N/A'); e.g. F11 in Experimental.",
            "- Writes `cluster-analysis-results.xlsx`. The Table 3 'Average' row is not produced by any script.", "",
            "### euclidean-distance.py",
            "- `adjusted_euclidean_distances`: for each site pair, sum (a−b)² over factors where both are "
            "non-zero, divide by the count of such factors, take sqrt. This is exactly the paper's formula "
            "(an RMS difference over co-applicable factors).",
            "- Builds the full 111×111 matrix with a double loop, then divides by `np.nanmax` of the matrix "
            "(the single largest pairwise distance).",
            "- Mean and median over the upper triangle. **Mode = `scipy.stats.mode` of the raw float distances "
            "(no rounding or binning), despite the code comment saying it is 'rounded for better grouping'.** "
            "Because RMS over integer codes only takes values sqrt(k/m)/max, exact ties are common, so this "
            "returns the most frequent exact value.",
            "- Histogram with 20 bins (figure only).",
            "- `squareform` on the normalized DataFrame → `linkage(method='average')` → "
            "`fcluster(..., 3, criterion='maxclust')` → `website_clusters.xlsx`; dendrogram and an ordered "
            "heatmap (seaborn).",
            "- No random elements; no k-selection, cophenetic correlation, or stability analysis anywhere.",
            "- The README says to run `cluster-analysis.py` and `euclidean-distance.py`; "
            "`implementation-rates.py` is not mentioned.", ""]
    write_report("00_inventory.md", "\n".join(out))
    print("step0 done")


if __name__ == "__main__":
    main()
