# FINDINGS — Re-analysis of Ramat et al., "Passkeys in the Wild" (SOUPS 2026)

Data and code: Zenodo record 20709272 (authors' files only; no new data). Everything here regenerates with
`python run_all.py`. Detailed reports: `reports/00–04`. Judgment calls: `DECISIONS.md`.

> **Phase 2 update (2026-11-25).** The frozen baseline for follow-up work is in `baseline/`; see `baseline/BASELINE_RESULTS.md` and Table B5. Phase 2 changes the following points of this Phase 1 report:
> 1. **Baseline method.** The baseline uses V1 (no structural-N/A recode) and the authors' RMS distance ÷ 2, not Gower/V2 as §7 recommended. Gower (S3) and V2 (S6) are now sensitivity analyses. The minimal-deviation principle was set by the user.
> 2. **The 4-site split (Binance, Cash App, Lowes, OneLog; bullets 4 and 8, H2 row).** It does separate in the baseline, but it disappears when the 11 rule-exception cells are recoded to follow the paper's stated rule (S1b, null p = 0.65), and it does not survive Holm correction. It should not be read as a meaningful group. Its separation depends on how those cells are coded.
> 3. **Selective cluster.** Merging F09 and F10 alone already dissolves it (best Jaccard 0.25). The F20/F21 recode is not needed for that.
> 4. **Significance.** No permutation p-value from either phase (92 in total) stays below 0.05 after Holm correction. The p-values quoted in bullets 7–8 and the H6 row are uncorrected. At 500 permutations, the floor of 1/501 makes a family of this size impossible to pass.
> 5. **Rounding (§3).** The authors' Table 2 uses Python `round()` (half-even). The project uses exact round-half-up. No cell is an exact .5 tie, so both rules give the same integers.
> 6. The Phase 1 "best-supported" profile (Gower/V2/109, Task 4g) is superseded by the baseline cluster validation (Table B4).

## 1. Executive summary

1. **The pipeline reproduces exactly.** My independent distance matrix is bit-identical to the authors'. Average linkage at k = 3 gives the same 89 / 20 / 2 partition with the same members (ARI = 1.00). Table 2 matches 28/28, and the summary statistics reproduce as 0.57 / 0.56 / 0.55. *Confidence: High.*
2. **Every odd number in Table 3 comes from `math.ceil` in the authors' script, not from a data error.** 12 of 84 cells are rounded *up* (e.g. F03 Standard = 44/89 = 49.4% → "50"). Another 6 Experimental cells print 0% where the rate is undefined (all N/A). The Experimental "Average 34" counts those undefined cells as 0; the mean over defined factors is 43.2. Table 2's F01 = 90 and F18 = 42 are correct; the "implied 91/43" values come from the ceiling-inflated Table 3. *High.*
3. **H1 is confirmed. F09 (HSK-Setup) and F10 (Cross-Device-Setup) are the same column:** they agree on 111/111 sites (κ = 1.0). *High.*
4. **H2 is confirmed. The Selective cluster equals "F09 = non-match".** That single rule reproduces the Standard/Selective split for 109/109 sites, and a depth-1 decision tree splits only on F09. 16 of the 17 F20 partials and 16 of the 18 F21 partials coincide with an F09/F10 non-match. Merging F09 and F10 and removing the copied information from F20/F21 (V1) dissolves Selective: 16 of its 20 sites rejoin the main group (ARI vs paper = 0.33). The 4 sites that stay apart (Binance, Cash App, Lowes, OneLog) are exactly the sites coded as *rejecting* roaming authenticators at login, not merely "partial". *High.*
5. **H3 is confirmed. The mean pairwise distance is almost entirely a function of each factor's prevalence.** The analytic marginal prediction of the mean squared distance (1.0832) matches the permutation mean (1.0829). The observed value (1.0942) departs from the null by a statistically detectable but small amount: about 1% (z ≈ 16; −0.45% for the un-normalized mean RMS). "0.57 = moderate consistency" therefore restates the implementation rates. *High.*
6. **H5 is confirmed. One pair, Free Tax USA vs LGTM, sets the 0–1 scale**, and it involves LGTM as hypothesized. Removing LGTM and Tailscale moves the mean from 0.567 to 0.558 when the old max is kept, then to 0.594 after re-normalizing to the new maximum (set by Air New Zealand vs OneLog). On absolute scales the same data give a mean of 0.51 (RMS ÷ 2) or 0.29 (Gower), and Gower distances do not change when sites are added or removed. *High.*
7. **H6 is partly confirmed. Three clusters are not what the data prefer, and LGTM and Tailscale drive most of the "structure".** On all 111 sites, every criterion picks k = 2, and that k = 2 only separates LGTM and Tailscale. The paper's k = 3 silhouette is 0.20, below the 0.25 threshold for "no substantial structure", and the merges below the top split sit at nearly equal heights: 0.650, 0.611, 0.603, 0.600. *High.*
8. **Without the two outliers, the only structure left is weak and is the roaming-authenticator split.** On the remaining 109 sites with the paper's metric, k = 2 recovers Selective vs Standard exactly. But its silhouette is only 0.20, it barely beats the column-shuffle null (95th percentile 0.193, p = 0.028), and single linkage does not recover it (ARI 0.06). It is bootstrap-stable (Jaccard 0.89) because one deterministic attribute, counted four times, defines it. With the duplication removed (Gower/V2 or paper/V1), the best 109-site solution is 105 vs those same 4 login-rejecting sites (silhouette 0.34, p = 0.03). *Medium-High.*
9. **H4: structural N/A is real, but the predicted bias is mostly absent.** The recode changes 76 cells in 61 sites (53 of them are F16 cells where F15 = non-match). Coding them as non-match makes most affected sites *closer* to the rest, not farther: Gower distance rises for 3/8 of the weakest sites and 14/53 of the others. LGTM moves from 0.563 to 0.521. The reason is that the recoded factors are mostly non-match among applicable sites anyway (F25 77%, F26 70%). The k = 3 partition is identical (ARI = 1.0). *Medium-High.*
10. **Per-factor consistency is the informative view.** Core factors are near-universal: F19, F08, F24, F12, F05, F23 and F01 all have ≥ 82% pairwise agreement. Supporting features split the sample roughly in half: F04, F16, F15, F03, F18, F22 and F02 sit at 45–54%. Also, F22's "21% fail" is 20.7% of all 111 sites but **37.1% of the 62 sites that have an app**. *High.*

## 2. Verdict table

| Hypothesis | Verdict | Key evidence | Reference |
|---|---|---|---|
| **H1** F09 ≡ F10 | **Supported** | 111/111 agreement; κ = 1.0; Cramér's V = 1.0 | `reports/02` §2b; `tables/t2a_factor_pair_agreement.csv`; `figures/t2a_factor_agreement_heatmaps.png` |
| **H2** F20/F21 partials derived from F10/F09; Selective = "blocks roaming authenticators" | **Supported** (6 sites / 11 cells depart from the rule) | 16/17 F20 and 16/18 F21 partials are rule-derived. Exceptions: Minter (F20, F21) and Crowdin (F21) are partial without a setup failure; Binance, Cash App, Lowes and OneLog fail setup but are coded non-match, not partial; those 4 are the only Selective sites that stay separate once the duplication is removed. F09 alone separates Selective from Standard 109/109. V1: Selective → 4 sites, ARI 0.33. V1c (no roaming info): Selective fully absorbed. | `reports/02` §2c, §2e, §2f; `tables/t2e_variant_clustering.csv`, `t2f_decision_trees.csv` |
| **H3** Mean distance reflects marginals | **Supported** | Raw mean 1.0233 vs null 1.0280 (−0.45%). Mean squared distance: observed 1.0942, analytic 1.0832, null 1.0829 (+1%, z ≈ 16: detectable but small). Exact identity holds on the 19 complete factors. The normalized mean's larger gap (0.567 vs 0.672) is caused by the max (1.81 vs 1.53), not by the mean. | `reports/03` §3a; `tables/t3a_*.csv`; `figures/t3a_permutation_null_mean_distance.png` |
| **H4** Structural N/A makes weak sites look similar | **Partially supported** (missingness real; predicted effect largely refuted) | 76 recoded cells across 61 sites. Distance to others rises for only 3/8 weakest and 14/53 other recoded sites. LGTM 0.563 → 0.521 and Tailscale 0.512 → 0.485 move *closer*; Papermark moves away (rank 27 → 14). k = 3 partition V1 vs V2: ARI = 1.0. Mechanism: the recoded factors are mostly non-match anyway. | `reports/03` §3c; `tables/t3c_H4_recoded_sites.csv`; `data/derived/V2_recoded_cells.csv` |
| **H5** Max normalization anchors the scale to one extreme pair | **Supported** (the pair is Free Tax USA–LGTM) | Drop LGTM and Tailscale: mean 0.567 → 0.558 keeping the old max → 0.594 after re-normalizing (new max pair Air New Zealand–OneLog); median 0.565 → 0.601. Leave-one-site-out range 0.563–0.585. Gower values are pairwise-invariant. | `reports/03` §3e; `tables/t3e_max_anchor.csv` |
| **H6** 3-cluster solution not well supported | **Partially supported** | Best k = 2 everywhere on 111 sites, and that split is only LGTM+Tailscale (paper: silhouette 0.300 at k = 2 vs 0.204 at k = 3; gap 0.148 vs 0.040). Single and Ward linkage disagree with the paper (ARI 0.19 / 0.37). On the 109 non-outlier sites, Selective vs Standard is the best k = 2 split and is bootstrap-stable (0.89), but weak (silhouette 0.20; null 95th pct 0.193, p = 0.028). Without the duplicated factors it shrinks to 4 sites. | `reports/04`; `tables/t4b_k_selection.csv`, `t4c_linkage_ari.csv`, `t4d_bootstrap_jaccard.csv`, `t4e_*`; `figures/t4b_k_selection.png`, `t4_dendrogram_paper_V0.png` |

## 3. Reproduction status

**Matched exactly**
- Distance matrix: bit-identical to the authors' function, max abs difference 0.
- Partition: 89 / 20 / 2, with the Selective and Experimental members exactly as listed in the paper.
- Table 2: all 28 values. The authors' script rounds with Python `round()` (half-even); our check uses exact round-half-up on the integer counts. No rate is an exact .5 tie, so both rules give the same integers (Phase 2, `baseline/work/p1_rounding_check.csv`).
- Table 3: all 84 cells equal the script output.
- Summary statistics: mean 0.5665 (0.57), median 0.5650 (0.56), exact-value mode 0.5536 (0.55).
- Re-running the scripts regenerates `implementation-rates.xlsx`, `cluster-analysis-results.xlsx` and `website_clusters.xlsx` identical to the published files.

**Did not match, or is misleading, with likely causes**

| Issue | Cause |
|---|---|
| `cluster-analysis.py` crashes in a clean env | Unused `from click import group`; `click` is not in requirements.txt |
| 12 Table 3 cells are 1 point high (F01, F03, F04, F05, F13, F15, F16, F18, F22, F25, F27 Standard; F28 Selective) | `math.ceil` instead of rounding; not stated in the paper |
| 6 Experimental cells (F07, F11, F25–F28) printed as 0% | All sites N/A; the script prints 0 instead of "undefined" |
| Table 3 Average row (Experimental 34) | Mean of ceiling values with undefined = 0; the defined-factor mean is 43.2. No script produces it |
| Mode 0.55 | Most frequent *exact* float. It changes to 0.51 (2-dp rounding), 0.505 (0.01 bins), 0.59 (0.02 bins), 0.575 (0.05 bins or the authors' own 20-bin histogram) |
| Cluster numbers in `website_clusters.xlsx` differ from the paper's | fcluster numbering (Experimental = 1, Standard = 3); same partition |
| User's suspected "F01 90 vs 91 / F18 42 vs 43" | Not errors in Table 2; artifacts of the ceiling in Table 3 |

## 4. Corrected headline numbers vs the paper

| Quantity | Paper | Reproduced (paper method) | Corrected / alternative |
|---|---|---|---|
| Mean pairwise distance | 0.57 | 0.5665 | RMS on absolute scale (÷2): 0.512 (V0), 0.509 (V2). Gower: 0.286 (V0), 0.277 (V2). Marginals-only null of the same statistic: 0.672 (normalized) / 1.028 raw vs 1.023 observed |
| Median | 0.56 | 0.5650 | Gower 0.280 (V0), 0.271 (V2); paper method without LGTM and Tailscale: 0.601 |
| Mode | 0.55 | 0.5536 (exact) | 0.505–0.59 depending on bin width; not a stable statistic |
| Max-anchoring pair | not reported | Free Tax USA–LGTM, RMS 1.806 of 2 | Gower is not normalized |
| Number of clusters | 3 | 3 (by construction) | Best k = 2 in every variant = 2 outliers vs the rest; on the other 109 sites, a weak 2-way split (Selective vs Standard with the paper's factors; 4 vs 105 without the duplication) |
| "80% follow similar practices" | 89/111 | 80.2% | V1/V2 (redundancy removed): 105/111 = 94.6%; best k = 2: 109/111 = 98.2% |
| Selective cluster | 20 sites | 20 | = the 20 sites with F09/F10 non-match; under V1/V2 only 4 sites (Binance, Cash App, Lowes, OneLog) separate |
| Experimental cluster | 2 sites | LGTM, Tailscale | Two outliers (no management UI or delete option), not a cluster |
| Silhouette at k = 3 | not reported | 0.204 | Paper metric, 109 sites, k = 2: 0.202; Gower/V2, 109 sites, k = 2: 0.339 |
| F22 failure rate | "21%" | 23/111 = 20.7% | 23/62 sites with an app = **37.1%** |
| Table 3 Experimental average | 34 | 33.9 (ceil, undefined = 0) | 43.2 over defined factors |

## 5. Paper claims

**Still stand**
- The coded data and the cluster partition are exactly what the authors' code produces.
- Core required features are near-universal: Fallback-Authentication 98%, Settings-Setup 97%, Delete-Option 97%, Multicreation 95%, Management-UI 93%, Promotion 90%, each with ≥ 82% pairwise agreement.
- "Supporting features remain uneven": F03, F04, F15, F16, F18, F22 and F02 split sites near 50/50.
- A large majority of sites look alike. This is *stronger* after correction (95–98%), but because there is little cluster structure at all, not because a "Standard" group is well defined.

**Need rewording**
- "Moderate consistency (mean 0.57)": the number is a dataset-relative transform of per-factor prevalence. Report per-factor agreement/entropy instead (Fig. `t3b_per_factor_consistency`), or an absolute metric such as Gower.
- "Selective cluster": describe it as "the 20 sites that do not allow roaming authenticators (security keys and cross-device) at registration". That is one WebAuthn configuration choice, counted four times in the factor set.
- "Experimental cluster": two outlier sites, LGTM and Tailscale, which have no management UI and no delete option.
- "Core passkey support is converging": a single cross-sectional snapshot cannot show *convergence* (a trend). It can show high current agreement on core factors.
- Table 3 should use conventional rounding and print "–" for undefined cells. F22's failure rate should use sites with an app as the denominator.

**Do not hold**
- That three clusters describe the data. No k-selection criterion chooses 3, and the silhouette at k = 3 is below 0.25. Beyond the two outliers, the only structure that beats a random null is one duplicated attribute, and it beats the null only narrowly.
- That the mean/median/mode distances are comparable across studies or over time, as the paper's suggested longitudinal use would require. They depend on the single most extreme pair in each sample.
- That the mode 0.55 is meaningful: it depends on binning.

## 6. Limits of this re-analysis (not fixable without new data)

- **Attribution.** The data cannot separate site behaviour from browser, OS or password-manager behaviour. For example, it cannot show whether a missing cross-device option comes from `authenticatorAttachment: "platform"` or from the test platform, or whether the autofill result (F18) depends on the browser. H1's "one WebAuthn setting" explanation is *plausible but unverified*; confirming it needs request-level inspection of each site's WebAuthn options.
- **The rule-derived partials cannot be undone.** For the 16 sites with F20/F21 = partial, I cannot tell whether a roaming authenticator would have been accepted at sign-in had it been registrable. The recode to "accepted at login" is an assumption.
- **Rule exceptions.** 11 cells in 6 sites (Minter, Crowdin; Binance, Cash App, Lowes, OneLog) depart from the stated coding rule. They may be coding errors or genuine behaviour; deciding needs the original evidence (screenshots or notes), which was not released.
- **Single snapshot, single platform configuration, session state.** Session age, account age, region, A/B tests and device coverage are not in the data.
- **Coding reliability.** The release has no inter-rater data, so measurement error cannot be quantified. All stability results assume the codes are correct.
- **Sample frame.** passkeys.directory is a self-selected list. Results do not generalize to "the web".
- **Ordinal treatment.** Both metrics treat 1/2/3 as equally spaced. "Partial" is rare (it appears in only 7 factors), so most factors are effectively binary.

## 7. Open questions and recommended next steps

Open questions:
- Do the 20 roaming-blocking sites share a library or identity provider? Category is in the data, but provider is not.
- Are the 6 rule-exception sites coding errors or genuine behaviour?
- Would weighting factors by guideline priority (RP > OP > AP), instead of equal weights, change the picture?

Recommended next steps for a follow-up paper:
1. **Redesign the factor set before collecting data.** Collapse logically dependent factors (F09/F10; F20/F21 coded independently of setup), and record structural dependencies (F23 → F15 → F16; F24 → F25–F28) explicitly as "feature absent". The variants V1/V2 here show how.
2. **Report per-factor consistency** (agreement, entropy and full/partial/non/N/A counts) as the primary result. Use an absolute, sample-invariant metric (Gower with fixed scale ranges) for any site-to-site comparison, so that longitudinal comparison is valid.
3. **Validate any clustering:** k-selection (silhouette, gap), cophenetic correlation, linkage sensitivity, bootstrap stability, and a column-permutation null. Report outliers as outliers. `src/task4_clustering.py` can be reused directly.
4. **Capture WebAuthn request parameters** (`authenticatorAttachment`, `residentKey`, `userVerification`, hints) alongside the UX coding. This tests H1's mechanism directly and separates site, browser and platform effects.
5. **Repeat the snapshot** with two coders, an inter-rater statistic, and at least two browser/OS configurations. Treat the second wave as a true longitudinal comparison using the fixed-scale metric.
