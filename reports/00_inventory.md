# 00 — Data inventory

Source: Zenodo record 20709272 (CC BY 4.0), downloaded via the Zenodo API into `data/raw/` (files set read-only). MD5 of each downloaded file was checked against the checksum published in the Zenodo API and against the copies already in the project root; all 12 matched (`data/raw_checksums.txt`).

## Files

| file | bytes | md5 |
|---|---|---|
| analyze.xlsx | 32933 | f31a1c6897320609cdd59c224ec222a6 |
| cluster-analysis-results.xlsx | 5773 | 631d86e3bf8f1d01b18bf9b979da89e9 |
| cluster-analysis.py | 1963 | 3f7ac2d494bc9729729340ba11362268 |
| dendrogram.png | 277087 | 880966d0b760333f3ef8da2db477dba9 |
| euclidean-distance.py | 8488 | 32ead2ab0fe6a65456a30c39104bc617 |
| euclidean_distances.pdf | 13619 | 30ccde2588c0cd07eea5c6060faa2260 |
| heatmap.pdf | 227084 | 873b345b072b9aef53b31ea8282d6f01 |
| implementation-rates.py | 1756 | 56a5ce333fdb2dea6654214d5cf8338f |
| implementation-rates.xlsx | 6180 | 44eef362d40b27d732f6e734f3cb437a |
| README.md | 1251 | 1b562721e520eeb62791597877b7c8fc |
| requirements.txt | 47 | d82de8542166643b161e808944d452cf |
| website_clusters.xlsx | 6691 | 47407fe9aabe80fdf56fed30d5acaa1a |

## Workbooks (all sheets)

- **analyze.xlsx / Sheet1**: 111 data rows x 33 columns. Header: 'Websites', 'Cluster', 'Ranking', 'URL', 'Category', 'Promotion ', 'Priority ', 'HSK-Awareness ' …
- **cluster-analysis-results.xlsx / Sheet1**: 28 data rows x 4 columns. Header: 'Factor', 'Cluster 1 %', 'Cluster 2 %', 'Cluster 3 %'
- **implementation-rates.xlsx / Sheet1**: 28 data rows x 7 columns. Header: 'Factor', 'Full Matches', 'Partial Matches', 'Non-Matches', 'Not Applicable', 'Denominator Used', 'Implementation Rate (%)'
- **website_clusters.xlsx / Sheet1**: 111 data rows x 2 columns. Header: 'Website', 'Cluster'

Every workbook has exactly one sheet (`Sheet1`).

## analyze.xlsx — the coded data

- Rows = sites: **111** (expected 111). Site identifier: column `Websites`.
- Metadata columns: `Websites`, `Cluster` (the paper's cluster label, stored as data), `Ranking` (integer, presumably a traffic rank), `URL`, `Category` (13 categories).
- Factor columns: **28** (expected 28), identified only by name (e.g. `'Promotion '`, most with a trailing space); there are no F-numbers in the file. Column order equals F01–F28 of the paper, which the code asserts. They are renamed F01–F28 internally.
- Cell values: {0: 235, 1: 958, 2: 141, 3: 1774}; all integers; all in {0,1,2,3}: **True**. Blank cells: **0**.
- Duplicate site names: **0** (also 0 after case/whitespace folding). Names with stray whitespace: ['Australia  Government', 'Level1Techs '] (kept verbatim as IDs).
- Category counts: {'Information Technology': np.int64(51), 'E-Commerce': np.int64(14), 'Finance': np.int64(14), 'Lifestyle & Leisure': np.int64(8), 'Authentication Provider': np.int64(6), 'Travel and Hospitality': np.int64(4), 'Social Media': np.int64(3), 'Other': np.int64(3), 'Education': np.int64(2), 'Government': np.int64(2), 'Productivity': np.int64(2), 'Automotive': np.int64(1), 'Entertainment': np.int64(1)}

### Per-factor value counts

| id | name | pattern | N/A(0) | non(1) | partial(2) | full(3) |
|---|---|---|---|---|---|---|
| F01 | Promotion | RP | 0 | 11 | 0 | 100 |
| F02 | Priority | RP | 0 | 71 | 0 | 40 |
| F03 | HSK-Awareness | SP | 0 | 63 | 0 | 48 |
| F04 | Educational-Resources | AP | 0 | 54 | 5 | 52 |
| F05 | Naming-Conventions | AP | 0 | 8 | 0 | 103 |
| F06 | Registration-Setup | OP | 0 | 83 | 9 | 19 |
| F07 | OTP-Setup | OP | 84 | 25 | 0 | 2 |
| F08 | Settings-Setup | RP | 0 | 3 | 0 | 108 |
| F09 | HSK-Setup | SP | 0 | 20 | 0 | 91 |
| F10 | Cross-Device-Setup | OP | 0 | 20 | 0 | 91 |
| F11 | Recovery-Setup | OP | 24 | 84 | 0 | 3 |
| F12 | Multicreation | OP | 0 | 6 | 0 | 105 |
| F13 | Setup-Authentication | AP | 0 | 78 | 4 | 29 |
| F14 | Setup-Notification | OP | 0 | 22 | 0 | 89 |
| F15 | Update-Option | AP | 4 | 57 | 0 | 50 |
| F16 | Update-Notification | OP | 60 | 24 | 0 | 27 |
| F17 | Sign-In-UI | RP | 0 | 18 | 0 | 93 |
| F18 | Autofill-Feature | RP | 0 | 64 | 0 | 47 |
| F19 | Fallback-Authentication | RP | 0 | 2 | 0 | 109 |
| F20 | Cross-Device-Usage | OP | 0 | 4 | 17 | 90 |
| F21 | HSK-Usage | SP | 0 | 4 | 18 | 89 |
| F22 | Mobile-App-Usage | OP | 49 | 23 | 0 | 39 |
| F23 | Management-UI | RP | 0 | 8 | 0 | 103 |
| F24 | Delete-Option | RP | 0 | 3 | 0 | 108 |
| F25 | Authenticator-Cleanup | OP | 3 | 83 | 0 | 25 |
| F26 | Deletion-Authentication | AP | 3 | 76 | 5 | 27 |
| F27 | Deletion-Notification | OP | 3 | 34 | 0 | 74 |
| F28 | Deletion-Confirmation | OP | 5 | 10 | 83 | 13 |

21 of 28 factors never use the 'partial' code (F01, F02, F03, F05, F07, F08, F09, F10, F11, F12, F14, F15, F16, F17, F18, F19, F22, F23, F24, F25, F27), so for them the 4-level scale is effectively binary (+N/A).

## Cluster labels

Cluster labels live in two places: (1) column `Cluster` of `analyze.xlsx` (1/2/3 = Standard/Selective/Experimental, sizes {1: np.int64(89), 2: np.int64(20), 3: np.int64(2)}), and (2) `website_clusters.xlsx` (output of `euclidean-distance.py`, `fcluster` labels, sizes {1: np.int64(2), 2: np.int64(20), 3: np.int64(89)}).

- analyze.xlsx Cluster 2 equals the paper's Selective list: **True** (n=20).
- analyze.xlsx Cluster 3 equals {Tailscale, LGTM}: **True**.
- Cross-tab analyze.xlsx `Cluster` vs website_clusters.xlsx `Cluster`: {(1, 3): 89, (2, 2): 20, (3, 1): 2}. The partitions are identical; only the label numbers differ (fcluster numbers clusters by tree order, so in website_clusters.xlsx Experimental = 1 and Standard = 3). Anyone joining the two files on the label number instead of the site name would mislabel 91 sites.

## Other workbooks

- `implementation-rates.xlsx` (28 rows): per factor Full/Partial/Non/N-A counts, the denominator (= 111 − N/A) and `Implementation Rate (%)` = round((full+partial)/denominator·100). This is the source of Table 2.
- `cluster-analysis-results.xlsx` (28 rows): per factor × cluster rate (columns `Cluster 1 %`, `Cluster 2 %`, `Cluster 3 %`, using the analyze.xlsx labels). Source of Table 3. It has no 'Average' row; Table 3's average row was computed elsewhere.
- `dendrogram.png`, `heatmap.pdf`, `euclidean_distances.pdf`: figures written by `euclidean-distance.py`.

## The authors' scripts — what they actually compute

### implementation-rates.py
- Reads `analyze.xlsx` from the working directory; factor columns = all columns except the 5 metadata.
- For each factor: rate = (#3 + #2) / (#1 + #2 + #3), i.e. N/A excluded from the denominator. Rounded with `round(x*100, 0)` (Python/numpy round-half-to-even on the float).
- Writes `implementation-rates.xlsx`. Matches the paper's description of Table 2.

### cluster-analysis.py
- **First line is `from click import group`. `click` is not in requirements.txt and is never used**; in a clean environment built from requirements.txt the script crashes with ModuleNotFoundError before doing anything.
- Groups sites by the `Cluster` column *stored in analyze.xlsx* (it does not recompute clusters).
- Rate per cluster = (#3 + #2)/(n − #N/A) like Table 2, **but rounded UP with `math.ceil`**, not rounded to nearest. This deviation is not described in the paper and explains several Table 3 entries (e.g. F03 Standard = 44/89 = 49.4% → 50).
- If every site in a cluster is N/A for a factor it reports 0% (not 'N/A'); e.g. F11 in Experimental.
- Writes `cluster-analysis-results.xlsx`. The Table 3 'Average' row is not produced by any script.

### euclidean-distance.py
- `adjusted_euclidean_distances`: for each site pair, sum (a−b)² over factors where both are non-zero, divide by the count of such factors, take sqrt. This is exactly the paper's formula (an RMS difference over co-applicable factors).
- Builds the full 111×111 matrix with a double loop, then divides by `np.nanmax` of the matrix (the single largest pairwise distance).
- Mean and median over the upper triangle. **Mode = `scipy.stats.mode` of the raw float distances (no rounding or binning), despite the code comment saying it is 'rounded for better grouping'.** Because RMS over integer codes only takes values sqrt(k/m)/max, exact ties are common, so this returns the most frequent exact value.
- Histogram with 20 bins (figure only).
- `squareform` on the normalized DataFrame → `linkage(method='average')` → `fcluster(..., 3, criterion='maxclust')` → `website_clusters.xlsx`; dendrogram and an ordered heatmap (seaborn).
- No random elements; no k-selection, cophenetic correlation, or stability analysis anywhere.
- The README says to run `cluster-analysis.py` and `euclidean-distance.py`; `implementation-rates.py` is not mentioned.
