# DECISIONS — judgment calls and their reasons

## Environment and data
1. **Data source.** Files were downloaded fresh from the Zenodo API (record 20709272) into `data/raw/` and set read-only. Copies were already in the project root. All 12 MD5s matched the Zenodo record and the local copies (`data/raw_checksums.txt`), so the two sources are interchangeable.
2. **Smart App Control.** On this machine Windows Smart App Control blocked every compiled numpy build. I did not change it myself. The user turned it off, and nothing else was changed.
3a. **Root `requirements.txt` was overwritten (disclosed).** The project root held a copy of the authors' original `requirements.txt` (MD5 d82de8542166643b161e808944d452cf). My `pip freeze` overwrote it with our pinned list (MD5 now 283c31c8…). The original is byte-identical in `data/raw/requirements.txt`. I re-hashed the other 11 root originals after the run, and all still match `data/raw_checksums.txt`.
3b. **Two environments.** `.venv_authors` is built only from the authors' requirements.txt and pinned in `requirements_authors.txt` (renamed `requirements-authors-lock.txt` in Phase 2). Task 1a runs their scripts with this interpreter, falling back to the analysis venv with a warning in the report if it is absent. `.venv` is the analysis environment, pinned in `requirements.txt`.
3. **Python version.** The only interpreter installed is Python 3.15.2, which is newer than the authors' "3.8+". The authors' `requirements.txt` is unpinned, so I installed current versions and pinned them in our `requirements.txt` (numpy 2.5.5, pandas 3.1.1, scipy 1.18.1, scikit-learn 1.9.1, matplotlib 3.11.2, openpyxl 3.1.5, seaborn 0.13.2). seaborn is included only so the authors' script can run.
4. **Two runs of the authors' scripts (1a).** Run 1 uses a clean environment, which shows the `click` crash. Run 2 adds a 2-line stub module named `click` on `PYTHONPATH`. This lets `cluster-analysis.py` run **without editing it**, because the import is unused. Each script runs in a fresh copy under `build/authors_run/`, so raw files are never overwritten.
5. **"Their-script value" for mean/median/mode.** `euclidean-distance.py` never prints these values; it only draws them as legend labels. I import the unmodified file and call its own functions, and I capture the values passed to `plt.axvline`.

## Task 1
6. **"My value" for Tables 2 and 3** uses round-half-up on the exact rate (conventional rounding). The exact rate is also reported. Where a cluster is entirely N/A for a factor, the rate is reported as *undefined*, not 0.
7. **Table 3 average row.** No script produces it. I tested four candidate definitions. The printed values equal the mean of the 28 ceiling-rounded script values, with undefined cells counted as 0.
8. **Mode.** I report the authors' method (most frequent exact float value) as the primary reproduction, plus 10 alternative binnings. I avoided a KDE mode because its bandwidth choice adds another arbitrary parameter.
9. **Cluster label matching.** Clusters are matched by membership, not by label number. fcluster numbers differ from the paper's numbers: in `website_clusters.xlsx`, Experimental = 1 and Standard = 3.

## Task 2
10. **Agreement statistics use only cells where both factors are applicable.** I added Cohen's κ, which was not requested, because raw agreement between two near-constant factors (e.g. F08, F19) is high by chance.
11. **V1 merge.** F09/F10 agreement is exactly 111/111, so they were merged into one column `F09+F10`, carrying the common value.
12. **V1 recode of F20/F21.** {2,3} → 3 and 1 → 1, as specified. Note that the 3 rule exceptions (Minter, Crowdin) also become 3.
13. **V1c (extra).** I added V1 with *all* roaming-authenticator information removed (F09+F10, F20, F21). It separates "redundancy" from "the underlying design decision".
14. **Decision trees.** These use all 28 V0 columns as numeric ordinal features, with `random_state` fixed. I report training accuracy and leave-one-out accuracy. F09 and F10 are identical, so which one the tree picks is a tie broken by column order.
15. **"Relabelled sites" in 2e.** Each new cluster is mapped to the paper cluster it overlaps most. A site counts as relabelled when its mapped label differs from its paper label.

## Task 3
16. **Permutation null (3a).** Each column is shuffled independently, N/A cells included, so each factor's N/A count is preserved. The normalized mean is re-normalized by each permutation's own maximum, exactly as the paper would. The un-normalized mean and mean-squared distance are also reported, because the max confounds the normalized statistic.
17. **Analytic expectation.** With N/A present, the per-pair denominator varies, so I use Σ π_f·2s²_f / Σ π_f (π_f = share of pairs where f is co-applicable). This is exact with no N/A. I verified it exactly on the 19 complete factors, and it matches the permutation mean to 3e-4.
18. **Per-factor "pair agreement"** counts unordered applicable pairs with identical codes. Entropy uses log base 3 over {1,2,3}, excluding N/A.
19. **V2 recode order.** The F24 rule runs first, then F23 (→ F15, F16), then F15 (→ F16). The F15 rule therefore also applies to F15 cells that were just recoded from N/A. F28 keeps 2 genuine N/A cells where F24 = full.
20. **V2-alt.** DEL_LEVEL = number of F24–F28 coded partial or full (0–5), computed from V2. Remaining N/A count as "not satisfied". For the paper metric, the level is mapped linearly onto 1–3 (1 + 2c/5) so that 0 is not read as N/A. For Gower it is stored as c+1 with range 5.
21. **Gower range = theoretical scale range** (2 for 1–3; 5 for DEL_LEVEL), not the observed range. The observed range would make Gower dataset-relative again, which is the problem H5 is about. All 28 original factors use both codes 1 and 3 (see the per-factor counts in the inventory), so for them the observed and theoretical ranges coincide and the choice changes nothing today. It matters only for future samples or subsets.
22. **"rms_abs" metric (extra).** The paper's RMS divided by its theoretical maximum of 2, not the observed max. It isolates the normalization effect from the distance definition.
23. **H4 site-level test (extra).** The "weakest sites" are the 8 with F23 or F24 = non-match. Their mean distance to all others is compared between V1 (structural N/A dropped) and V2 (coded non-match), using only absolute-scale metrics.

## Task 4
24. **Combinations.** (paper, V0) and (Gower, V2) as requested. I added (Gower, V0) and (paper, V2) to separate the metric effect from the recode effect.
25. **Ward.** Ward needs Euclidean input, so it runs on classical (Torgerson) MDS coordinates built from the positive eigenvalues. The negative-eigenvalue share is reported: 3% for the paper metric, about 28% for Gower.
26. **Merge-height gap at k** = the range of cut heights that yields exactly k clusters, i.e. height(merge k→k−1) − height(merge k+1→k). Best k = the largest gap.
27. **Bootstrap (Hennig clusterboot).** Average linkage on the resampled distance submatrix, with duplicates kept (distance 0). Jaccard is computed on the unique resampled sites, taking for each original cluster the best match among bootstrap clusters. The run uses k = 3 and the best k. One RNG stream is seeded from SEED + 4.
28. **Permutation null for silhouette.** I report the null at the observed best k, at k = 3, and with the null also maximized over k = 2..10. The last one is the fair comparison, because the observed best k was itself chosen by maximization.
29. **Outlier rule.** A site is flagged when its mean distance to its own cluster exceeds that cluster's 95th percentile, as specified. By construction this flags about 5% of each cluster. It is descriptive, not a test.
30. **109-site runs (added after review).** On the full sample, every k-selection criterion picked k = 2 = {LGTM, Tailscale} vs the rest. Silhouette rewards isolating far outliers, and the column-shuffle null also scatters those two all-non-match profiles. So the full-sample "beats the null" result could be detecting only the outliers. I repeated 4a–4f with LGTM and Tailscale removed for paper/V0, Gower/V2 and paper/V1 (tags `/109`).
30b. **4g "best-supported" solution = Gower/V2/109, k = 2 (105 vs 4).** It uses the corrected metric and variant, has the highest silhouette among the 109-site runs (0.339), is bootstrap-stable (0.997 / 0.96), and beats the maximized null (p = 0.03). Its k = 3 version (104 / 4 / 1) is profiled for comparison. LGTM and Tailscale are reported separately as outliers. Cluster names come from the data: the largest is "Main group", and the others are named by the factors they most lack.

## Seeds and reproducibility
31. A single seed, `SEED = 20260725`, is set in `src/common.py`. Task 3 uses `default_rng(SEED)` and Task 4 uses `default_rng(SEED + 4)`. Re-running `python run_all.py` from a clean state regenerates all outputs.


# Phase 2 — Minimal-deviation baseline (2026-11-25)

The baseline decisions (V1 factor set, RMS distance ÷ 2, average linkage, the paper's summary statistics plus per-factor consistency, and the reporting fixes) were set by the user and are implemented as given. The entries below are my own judgment calls. Deviations from the authors' method are listed separately in `baseline/DEVIATIONS.md`.

## P1 — Clean-up
P1. **requirements.txt.** The root `requirements.txt` was restored as a byte-identical copy of `data/raw/requirements.txt` (SHA-256 equality checked). Our pins were renamed to `requirements-lock.txt` (analysis, now also pinning pytest) and `requirements-authors-lock.txt` (authors-only environment).
P2. **README.** The root `README.md` is one of the authors' original files, so I did not edit it. Our documentation is in `README-reanalysis.md`.
P3. **Rounding contradiction resolved.** The code showed that the authors' `implementation-rates.py` uses Python `round()` on a float (round-half-even), `cluster-analysis.py` uses `math.ceil`, and my Phase 1 check used `floor(x + 0.5)` on floats. The baseline and the Phase 1 Task 1 check now both use **exact round-half-up on integer counts** (`baseline.rounding.pct_half_up`, (200·num + den) // (2·den)), which avoids floating-point ties. I checked every reported rate cell: 28 Table 2 cells, 84 Table 3 cells and 27 baseline cells. **None is an exact .5 tie, so half-up and half-even give the same integer in every cell** (`baseline/work/p1_rounding_check.csv`). FINDINGS.md §3 was reworded to match. The 12 Table 3 cells that differ from the published values differ because of `math.ceil`, not because of half-up vs half-even.

## P2 — Baseline dataset
P4. **Column name `F09_F10`** (CSV- and pandas-friendly) for the merged factor "F09+F10". It sits at F09's position.
P5. **Frozen CSVs are written with LF line endings**, so their SHA-256 checksums (tested) do not depend on the operating system.
P6. **Extra file `baseline/data/rule_exceptions.csv`** lists the 11 cells. A cell departs from the rule when (i) F20/F21 is partial although F10/F09 is supported, or (ii) F10/F09 is not supported but F20/F21 is not partial.
P7. **Flags only.** `outlier_flag` (LGTM, Tailscale, as identified in Phase 1) and `rule_exception_flag` do not remove or alter any site. `paper_cluster` is kept in the V0 file for comparison. URL was not requested and is not included; it remains in the raw data.

## P3 — Module
P8. **One configuration point:** `src/baseline/config.py`, with optional `PASSKEYS_PROJECT_ROOT`, `PASSKEYS_RAW_DIR` and `PASSKEYS_BASELINE_DIR` environment overrides.
P9. **`rms_distance(scale="none")`** was added next to "theoretical" and "observed_max". The bit-identity test against the authors' function needs it.
P10. **`implementation_rates(rounding=...)`** also accepts "half_even" and "ceil", so the authors' published numbers can be regenerated. Undefined rates are nullable `Int64` (<NA>) and are printed as "–".
P11. **`cluster_validation`** needs `data` and `dist_fn` for the permutation null, because shuffling acts on codes, not distances. The null silhouette is maximized over k in each permutation, exactly like the observed value. Bootstrap stability is computed at the paper's k = 3 and the silhouette-selected k only, to limit run time.

## P6 — Tests
P12. **Expectations are frozen in `tests/fixtures/baseline_expected.json`** by `tools/freeze_expected.py`, which `run_all.py` never calls. A test therefore fails if a later change moves a value. The freeze was run once, after the LF fix.
P13. The bit-identity test imports `data/raw/euclidean-distance.py` read-only. Importing it only defines functions and writes nothing.

## P4 — Sensitivity
P14. **Conditions.** S1b recodes the 11 cells to follow the rule: F20 (F21) becomes 2 where F10 (F09) = 1. A partial whose setup factor is supported (Minter F20/F21, Crowdin F21) becomes 3, because the rule reserves partial for setup failures and the site does accept the authenticator at login. In V1 terms, only the 4 setup-failing sites change (F20/F21 1 → 3). S2 removes LGTM and Tailscale from every analysis. S3 uses Gower with theoretical ranges. S4 merges partial codes on V1. S5 compares V0, V1-merge-only and V1. S6 uses V2. Each condition i uses seed SEED + 100·i.
P15. **"Remaining sites" (C5, C6)** means the condition's sample without LGTM and Tailscale. The full-sample k = 2 split always isolates those two, which would otherwise mask any other structure (Phase 1 advisor finding).
P16. **Criteria, fixed before reading the sensitivity results:**
- C1: F09 = F10 on 100% of sites.
- C2: |observed − permutation mean| / permutation mean of the mean distance: < 2% holds, < 5% weakens.
- C3: two parts, (a) the silhouette-selected k ≠ 3 and (b) silhouette(k = 3) < 0.25. Both → holds, one → weakens.
- C4: two parts, (a) LGTM and Tailscale have the two highest mean distances and (b) the k = 2 average-linkage split isolates exactly them. Both → holds, one → weakens.
- C5: a solution is robust if silhouette ≥ 0.25, every cluster has bootstrap Jaccard ≥ 0.75, the null maximized over k gives p < 0.05, ARI(average, complete) ≥ 0.8, and the smallest cluster has ≥ 6 sites. Checked at k = 3 and the selected k. No solution passes → holds; the selected k fails exactly one criterion → weakens; any solution passes all → fails.
- C6: a cluster of ≤ 5 sites in the selected solution with Jaccard ≥ 0.75 and null p < 0.05 → fails.
- C7: best Jaccard of any k = 3 cluster with the paper's Selective sites ≥ 0.75 → fails (Selective recovered).
- C8: the "widely implemented" set = baseline factors with ≥ 90% full matches. Minimum agreement ≥ 0.80 holds, ≥ 0.70 weakens.
- C9: the "supporting" set = baseline factors with agreement ≤ 0.60. All stay ≤ 0.65 → holds; ≥ 75% stay → weakens.
- C10: |Δ mean RMS/2| ≤ 0.02 holds, ≤ 0.05 weakens; n/a for Gower (different scale).

For V0-based conditions (S5), the merged factor maps to F09 and F10. C8 under S5 therefore reflects F20/F21's original partial codes; the reports say so.
P17. **S7 family.** All permutation p-values reported anywhere in the project: Phase 1 `t3a` (4) and `t4e` (21, which includes duplicated best-k/max rows, kept as reported, which is conservative), plus Phase 2's marginal-null, per-k and maximized silhouette nulls for every condition and scope: 92 in total. Holm is applied across all of them. Only C2, C5 and C6 involve a p-value; the other S7 cells are "n/a".
P18. **Monte Carlo floor (disclosed, not fixed).** With 500 permutations, p ≥ 1/501, so with m = 92 tests the smallest Holm-adjusted p is about 0.09. I kept n_perm = 500 as specified rather than raising it selectively, which would be a choice made after seeing results. The write-ups state that S7 shows the results do not survive a family-wise correction at this resolution, not that the effects are absent.

## P5 — Assets
P19. **Seriation (Fig. B2):** the spectral order (Fiedler vector of the similarity Laplacian, similarity = 1 − D/max). It uses no clustering or labels.
P20. **Style:** Okabe–Ito colours with distinct marker shapes per stage, the cividis colormap, 7 pt base font, 3.3 in (single) and 7 in (full) widths, PDF with embedded TrueType fonts, PNG at 300 dpi, and PDF metadata dates removed for reproducibility.
P21. **LaTeX booktabs** tables are written by a small in-house writer (`phase2_assets.to_booktabs`), which avoids the jinja2 dependency of `DataFrame.to_latex`.

## P7 — Write-ups
P22. `BASELINE_METHODS.md`, `BASELINE_RESULTS.md` and `AUTHOR_QUERIES.md` are **generated** by `src/phase2_writeups.py` from `baseline/work/` and the paper assets, so every number traces to a generated file. The only hand-entered numbers in the project are the paper's printed values, kept in `src/baseline/paper_values.py` with their locations in the paper.
P23. `CHECKSUMS.txt` holds the SHA-256 of every file under `baseline/` (except itself), plus the 12 raw inputs. It is written last.
