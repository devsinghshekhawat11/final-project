# 01 — Reproduction

## 1a. Authors' scripts, unchanged

Interpreter for 1a: `.venv_authors\Scripts\python.exe` (a venv built only from the authors requirements.txt). Installed there: contourpy==1.4.0, cycler==0.12.1, et_xmlfile==2.0.0, fonttools==4.69.0, kiwisolver==1.5.1, matplotlib==3.11.2, numpy==2.5.5, openpyxl==3.1.5, packaging==26.4, pandas==3.1.1, pillow==13.0.0, pyparsing==3.3.3, python-dateutil==4.0.0, scipy==1.18.1, seaborn==0.13.2, tzdata==2026.6. `click` importable: False. Each script was run from a fresh copy of `analyze.xlsx` + the script in `build/authors_run/`, so the read-only originals are never overwritten.

**Run 1, clean environment built from their requirements.txt:**

| script | exit_code | stdout | last_stderr_line |
|---|---|---|---|
| implementation-rates.py | 0 | Implementation rates calculated and exported! |  |
| cluster-analysis.py | 1 |  | ModuleNotFoundError: No module named 'click' |
| euclidean-distance.py | 0 | Hierarchical Clustering of Website Similarity Done! / Website Clusters exported to 'website_clusters.xlsx' / Ordered Heatmap of Pairwise Website Similarity Done! |  |

**Run 2, same, plus a 2-line stub module named `click` on PYTHONPATH** (their file is not edited; the import is unused, so a stub is enough):

| script | exit_code | stdout | last_stderr_line |
|---|---|---|---|
| implementation-rates.py | 0 | Implementation rates calculated and exported! |  |
| cluster-analysis.py | 0 | Cluster analysis done! |  |
| euclidean-distance.py | 0 | Hierarchical Clustering of Website Similarity Done! / Website Clusters exported to 'website_clusters.xlsx' / Ordered Heatmap of Pairwise Website Similarity Done! |  |

Regenerated outputs vs the published Zenodo outputs:

| output | regenerated | identical_to_published |
|---|---|---|
| implementation-rates.xlsx | True | True |
| cluster-analysis-results.xlsx | True | True |
| website_clusters.xlsx | True | True |
| dendrogram.png | True | binary figure; not byte-compared (fonts/timestamps) |
| heatmap.pdf | True | binary figure; not byte-compared (fonts/timestamps) |
| euclidean_distances.pdf | True | binary figure; not byte-compared (fonts/timestamps) |

## 1b. Independent re-implementation

Re-implemented from the paper's description (vectorised integer arithmetic, `src/common.py::rms_distance`), divided by the matrix maximum, average linkage (`scipy`), `fcluster(maxclust=3)`.

- Max |my distance − authors' function| over all 111² cells: **0.00e+00** (bit-identical: True).
- Raw (un-normalised) maximum RMS distance = 1.806421 = sqrt(3.2632); it is set by 1 pair(s): [('Free Tax USA', 'LGTM')].
- ARI(my k=3, analyze.xlsx `Cluster`) = **1.000**; ARI(my k=3, authors' website_clusters.xlsx) = **1.000**.
- My cluster sizes (by size): {1: 89, 2: 20, 3: 2}.

## 1c. Cluster sizes and membership

- Selective (paper list, n=20) == my 2nd-largest cluster: **True**; Experimental == my smallest cluster: **True**.
- Membership differences: none; none.

## 1c. Table 2 (overall implementation rate)

`exact_pct` = (full+partial)/(111−N/A)·100; `implied_by_table3` = Table 3's printed cluster rates weighted by each cluster's applicable n.

| factor | paper | their_script | published_xlsx | exact_pct | mine_round_half_up | denominator | implied_by_table3 |
|---|---|---|---|---|---|---|---|
| F01 | 90 | 90 | 90 | 90.09 | 90 | 111 | 90.80 |
| F02 | 36 | 36 | 36 | 36.04 | 36 | 111 | 36.10 |
| F03 | 43 | 43 | 43 | 43.24 | 43 | 111 | 43.70 |
| F04 | 51 | 51 | 51 | 51.35 | 51 | 111 | 51.80 |
| F05 | 93 | 93 | 93 | 92.79 | 93 | 111 | 93.50 |
| F06 | 25 | 25 | 25 | 25.23 | 25 | 111 | 25.30 |
| F07 | 7 | 7 | 7 | 7.41 | 7 | 27 | 7.80 |
| F08 | 97 | 97 | 97 | 97.30 | 97 | 111 | 97.30 |
| F09 | 82 | 82 | 82 | 81.98 | 82 | 111 | 82.00 |
| F10 | 82 | 82 | 82 | 81.98 | 82 | 111 | 82.00 |
| F11 | 3 | 3 | 3 | 3.45 | 3 | 87 | 3.60 |
| F12 | 95 | 95 | 95 | 94.59 | 95 | 111 | 94.70 |
| F13 | 30 | 30 | 30 | 29.73 | 30 | 111 | 30.30 |
| F14 | 80 | 80 | 80 | 80.18 | 80 | 111 | 80.40 |
| F15 | 47 | 47 | 47 | 46.73 | 47 | 107 | 47.50 |
| F16 | 53 | 53 | 53 | 52.94 | 53 | 51 | 53.70 |
| F17 | 84 | 84 | 84 | 83.78 | 84 | 111 | 84.10 |
| F18 | 42 | 42 | 42 | 42.34 | 42 | 111 | 42.90 |
| F19 | 98 | 98 | 98 | 98.20 | 98 | 111 | 98.30 |
| F20 | 96 | 96 | 96 | 96.40 | 96 | 111 | 96.40 |
| F21 | 96 | 96 | 96 | 96.40 | 96 | 111 | 96.40 |
| F22 | 63 | 63 | 63 | 62.90 | 63 | 62 | 63.50 |
| F23 | 93 | 93 | 93 | 92.79 | 93 | 111 | 93.10 |
| F24 | 97 | 97 | 97 | 97.30 | 97 | 111 | 97.40 |
| F25 | 23 | 23 | 23 | 23.15 | 23 | 108 | 23.60 |
| F26 | 30 | 30 | 30 | 29.63 | 30 | 108 | 29.70 |
| F27 | 69 | 69 | 69 | 68.52 | 69 | 108 | 69.30 |
| F28 | 91 | 91 | 91 | 90.57 | 91 | 106 | 90.80 |

## 1c. Table 3 (per-cluster rate) — cells where the paper differs from round-to-nearest

| cluster | factor | paper | their_script | exact_pct | n_applicable | ceil | round_half_up |
|---|---|---|---|---|---|---|---|
| 1 | F01 | 93 | 93 | 92.13 | 89 | 93 | 92 |
| 1 | F03 | 50 | 50 | 49.44 | 89 | 50 | 49 |
| 1 | F04 | 50 | 50 | 49.44 | 89 | 50 | 49 |
| 1 | F05 | 93 | 93 | 92.13 | 89 | 93 | 92 |
| 1 | F13 | 31 | 31 | 30.34 | 89 | 31 | 30 |
| 1 | F15 | 56 | 56 | 55.17 | 87 | 56 | 55 |
| 1 | F16 | 55 | 55 | 54.17 | 48 | 55 | 54 |
| 1 | F18 | 40 | 40 | 39.33 | 89 | 40 | 39 |
| 1 | F22 | 68 | 68 | 67.35 | 49 | 68 | 67 |
| 1 | F25 | 21 | 21 | 20.45 | 88 | 21 | 20 |
| 1 | F27 | 68 | 68 | 67.05 | 88 | 68 | 67 |
| 2 | F28 | 90 | 90 | 89.47 | 19 | 90 | 89 |

Table 3 average row — candidate definitions:

| cluster | definition | value | paper |
|---|---|---|---|
| 1 | mean of ceil'd script values (all 28) | 67.21 | 67 |
| 1 | mean of exact rates (defined factors only) | 66.85 | 67 |
| 1 | mean of exact rates, undefined=0 | 66.85 | 67 |
| 1 | mean of paper's printed values | 67.21 | 67 |
| 2 | mean of ceil'd script values (all 28) | 54.43 | 54 |
| 2 | mean of exact rates (defined factors only) | 54.38 | 54 |
| 2 | mean of exact rates, undefined=0 | 54.38 | 54 |
| 2 | mean of paper's printed values | 54.43 | 54 |
| 3 | mean of ceil'd script values (all 28) | 33.93 | 34 |
| 3 | mean of exact rates (defined factors only) | 43.18 | 34 |
| 3 | mean of exact rates, undefined=0 | 33.93 | 34 |
| 3 | mean of paper's printed values | 33.93 | 34 |

## 1c. Distance summary statistics

Mine (paper metric): mean **0.5665**, median **0.5650**, exact-value mode **0.5536**; min 0.0000, max 1.0000, SD 0.1200. Captured from the authors' own `similarity_measurements`: {'Mean': 0.5665064424298959, 'Mode': 0.5535807194106618, 'Median': 0.5649959558328952}.

Mode sensitivity to binning:

| method | mode | count_at_mode | note |
|---|---|---|---|
| exact float values (authors' stats.mode) | 0.5536 | 236 | runner-up values: 0.5859 (n=155), 0.5424 (n=137) |
| round to 3 decimals | 0.5540 | 236 | 2nd: 0.565 (n=166) |
| round to 2 decimals | 0.5100 | 271 | 2nd: 0.55 (n=236) |
| round to 1 decimals | 0.6000 | 2087 | 2nd: 0.5 (n=1667) |
| histogram, bin width 0.005 | 0.5075 | 256 | modal bin [0.505, 0.510) |
| histogram, bin width 0.01 | 0.5050 | 256 | modal bin [0.500, 0.510) |
| histogram, bin width 0.02 | 0.5900 | 465 | modal bin [0.580, 0.600) |
| histogram, bin width 0.025 | 0.5875 | 590 | modal bin [0.575, 0.600) |
| histogram, bin width 0.05 | 0.5750 | 1157 | modal bin [0.550, 0.600) |
| histogram, bin width 0.1 | 0.5500 | 2044 | modal bin [0.500, 0.600) |
| histogram, 20 bins over [min,max] (authors' figure) | 0.5750 | 1157 | modal bin [0.550, 0.600) |

## 1d. Discrepancy table (mismatches only; full table in `tables/t1d_discrepancy_table.csv`)

| metric | paper | their_script | mine | match | likely_cause |
|---|---|---|---|---|---|
| T3 C1 F01 | 93.0000 | 93.0000 | 92 | NO | script rounds UP (math.ceil): exact 92.13% of n=89 |
| T3 C1 F03 | 50.0000 | 50.0000 | 49 | NO | script rounds UP (math.ceil): exact 49.44% of n=89 |
| T3 C1 F04 | 50.0000 | 50.0000 | 49 | NO | script rounds UP (math.ceil): exact 49.44% of n=89 |
| T3 C1 F05 | 93.0000 | 93.0000 | 92 | NO | script rounds UP (math.ceil): exact 92.13% of n=89 |
| T3 C1 F13 | 31.0000 | 31.0000 | 30 | NO | script rounds UP (math.ceil): exact 30.34% of n=89 |
| T3 C1 F15 | 56.0000 | 56.0000 | 55 | NO | script rounds UP (math.ceil): exact 55.17% of n=87 |
| T3 C1 F16 | 55.0000 | 55.0000 | 54 | NO | script rounds UP (math.ceil): exact 54.17% of n=48 |
| T3 C1 F18 | 40.0000 | 40.0000 | 39 | NO | script rounds UP (math.ceil): exact 39.33% of n=89 |
| T3 C1 F22 | 68.0000 | 68.0000 | 67 | NO | script rounds UP (math.ceil): exact 67.35% of n=49 |
| T3 C1 F25 | 21.0000 | 21.0000 | 20 | NO | script rounds UP (math.ceil): exact 20.45% of n=88 |
| T3 C1 F27 | 68.0000 | 68.0000 | 67 | NO | script rounds UP (math.ceil): exact 67.05% of n=88 |
| T3 C2 F28 | 90.0000 | 90.0000 | 89 | NO | script rounds UP (math.ceil): exact 89.47% of n=19 |
| T3 C3 F07 | 0.0000 | 0.0000 | undefined | NO (undefined) | all sites N/A in this cluster; 0 is printed but the rate is undefined |
| T3 C3 F11 | 0.0000 | 0.0000 | undefined | NO (undefined) | all sites N/A in this cluster; 0 is printed but the rate is undefined |
| T3 C3 F25 | 0.0000 | 0.0000 | undefined | NO (undefined) | all sites N/A in this cluster; 0 is printed but the rate is undefined |
| T3 C3 F26 | 0.0000 | 0.0000 | undefined | NO (undefined) | all sites N/A in this cluster; 0 is printed but the rate is undefined |
| T3 C3 F27 | 0.0000 | 0.0000 | undefined | NO (undefined) | all sites N/A in this cluster; 0 is printed but the rate is undefined |
| T3 C3 F28 | 0.0000 | 0.0000 | undefined | NO (undefined) | all sites N/A in this cluster; 0 is printed but the rate is undefined |
| T3 average C1 | 67.0000 | 67.2100 | 66.8500 | yes (paper = mean of ceil'd script values) | no script computes the average row; paper = mean of the 28 ceil'd values with undefined (all-N/A) cells counted as 0 |
| T3 average C2 | 54.0000 | 54.4300 | 54.3800 | yes (paper = mean of ceil'd script values) | no script computes the average row; paper = mean of the 28 ceil'd values with undefined (all-N/A) cells counted as 0 |
| T3 average C3 | 34.0000 | 33.9300 | 43.1800 | paper reproduces script, NOT the true mean | no script computes the average row; paper = mean of the 28 ceil'd values with undefined (all-N/A) cells counted as 0; true mean over defined factors = 43.2 |

Totals: 121 checked values; Table 2 mismatches: 0; Table 3 cell mismatches: 18.

## Interpretation (analyst notes)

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
