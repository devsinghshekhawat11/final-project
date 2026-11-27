# 03 — The consistency metric (H3, H4, H5)

## 3a. H3 — mean distance vs a marginals-only null

Each factor column was shuffled independently across sites (1000 times, seed 20260725); this keeps every factor's distribution (including its N/A count) but destroys between-factor structure.

| statistic | observed | null_mean | null_sd | null_2.5% | null_97.5% | z | p_two_sided | observed_minus_null_pct |
|---|---|---|---|---|---|---|---|---|
| normalised_mean | 0.5665 | 0.6724 | 0.0170 | 0.6348 | 0.6998 | -6.2215 | 0.0010 | -15.7522 |
| raw_mean | 1.0233 | 1.0280 | 0.0008 | 1.0263 | 1.0295 | -5.6968 | 0.0010 | -0.4516 |
| raw_mean_sq | 1.0942 | 1.0829 | 0.0007 | 1.0815 | 1.0843 | 15.9798 | 0.0010 | 1.0498 |
| max | 1.8064 | 1.5298 | 0.0389 | 1.4697 | 1.6202 | 7.1040 | 0.0010 | 18.0854 |

**Analytic marginal prediction** of the mean squared RMS distance: Σ_f π_f·2s²_f / Σ_f π_f = **1.0832** (π_f = share of pairs where f is applicable to both; s²_f = variance of the factor's codes). Observed: **1.0942**; permutation mean: **1.0829**.

Exact-identity check on the 19 factors with no N/A: mean over pairs of the squared RMS distance = 1.001354; (1/p)·Σ 2s²_f = 1.001354 (difference 0.0e+00). The mean squared distance is exactly a function of the per-factor variances.

Per-factor contributions to the predicted mean: `tables/t3a_factor_contributions.csv`. Figure: `figures/t3a_permutation_null_mean_distance.png`.

## 3b. Per-factor consistency (V0), most to least consistent

`pair_agreement` = share of applicable site pairs with the same code (Σ n_k(n_k−1) / a(a−1)); `norm_entropy` = Shannon entropy over {1,2,3} / log 3. Figure: `figures/t3b_per_factor_consistency.png`.

| factor | name | full | partial | non | na | n_applicable | pair_agreement | norm_entropy | implemented_pct |
|---|---|---|---|---|---|---|---|---|---|
| F19 | Fallback-Authentication | 109 | 0 | 2 | 0 | 111 | 0.964 | 0.082 | 98.198 |
| F08 | Settings-Setup | 108 | 0 | 3 | 0 | 111 | 0.947 | 0.113 | 97.297 |
| F24 | Delete-Option | 108 | 0 | 3 | 0 | 111 | 0.947 | 0.113 | 97.297 |
| F11 | Recovery-Setup | 3 | 0 | 84 | 24 | 87 | 0.933 | 0.137 | 3.448 |
| F12 | Multicreation | 105 | 0 | 6 | 0 | 111 | 0.897 | 0.191 | 94.595 |
| F05 | Naming-Conventions | 103 | 0 | 8 | 0 | 111 | 0.865 | 0.236 | 92.793 |
| F23 | Management-UI | 103 | 0 | 8 | 0 | 111 | 0.865 | 0.236 | 92.793 |
| F07 | OTP-Setup | 2 | 0 | 25 | 84 | 27 | 0.858 | 0.240 | 7.407 |
| F01 | Promotion | 100 | 0 | 11 | 0 | 111 | 0.820 | 0.294 | 90.090 |
| F17 | Sign-In-UI | 93 | 0 | 18 | 0 | 111 | 0.726 | 0.403 | 83.784 |
| F09 | HSK-Setup | 91 | 0 | 20 | 0 | 111 | 0.702 | 0.429 | 81.982 |
| F10 | Cross-Device-Setup | 91 | 0 | 20 | 0 | 111 | 0.702 | 0.429 | 81.982 |
| F14 | Setup-Notification | 89 | 0 | 22 | 0 | 111 | 0.679 | 0.453 | 80.180 |
| F20 | Cross-Device-Usage | 90 | 17 | 4 | 0 | 111 | 0.679 | 0.525 | 96.396 |
| F21 | HSK-Usage | 89 | 18 | 4 | 0 | 111 | 0.667 | 0.539 | 96.396 |
| F25 | Authenticator-Cleanup | 25 | 0 | 83 | 3 | 108 | 0.641 | 0.492 | 23.148 |
| F28 | Deletion-Confirmation | 13 | 83 | 10 | 5 | 106 | 0.634 | 0.611 | 90.566 |
| F06 | Registration-Setup | 19 | 9 | 83 | 0 | 111 | 0.591 | 0.658 | 25.225 |
| F27 | Deletion-Notification | 74 | 0 | 34 | 3 | 108 | 0.565 | 0.567 | 68.519 |
| F13 | Setup-Authentication | 29 | 4 | 78 | 0 | 111 | 0.559 | 0.654 | 29.730 |
| F26 | Deletion-Authentication | 27 | 5 | 76 | 3 | 108 | 0.556 | 0.670 | 29.630 |
| F02 | Priority | 40 | 0 | 71 | 0 | 111 | 0.535 | 0.595 | 36.036 |
| F22 | Mobile-App-Usage | 39 | 0 | 23 | 49 | 62 | 0.526 | 0.600 | 62.903 |
| F18 | Autofill-Feature | 47 | 0 | 64 | 0 | 111 | 0.507 | 0.620 | 42.342 |
| F03 | HSK-Awareness | 48 | 0 | 63 | 0 | 111 | 0.505 | 0.623 | 43.243 |
| F15 | Update-Option | 50 | 0 | 57 | 4 | 107 | 0.497 | 0.629 | 46.729 |
| F16 | Update-Notification | 27 | 0 | 24 | 60 | 51 | 0.492 | 0.629 | 52.941 |
| F04 | Educational-Resources | 52 | 5 | 54 | 0 | 111 | 0.453 | 0.770 | 51.351 |

## 3c. Structural N/A recode (V2, V2-alt)

V2 = V1 + recodes. Cells changed: **76** across **61** sites (full list: `data/derived/V2_recoded_cells.csv`).

| rule | cells | sites |
|---|---|---|
| F15 non-match -> F16 N/A->1 | 53 | Adobe, Amazon, Authgear, Binance, Bitwarden, Canva, Cash App, Cloze, Corbado, Crowdin, Dinero, Ebay, Esl Gaming, Fastmail, FormX, Free Tax USA, FusionAuth, Glauca Digital, Heexy, Horizon, Kayak, Klemn, Konami, Link, LinkedIn, Lowes, Luno, Marshmallow, Migros, Minter, Money Forward, Mysites, Netfiles, Nintendo, OneLog, PayPal, PlayStation, Porkbun, Roblox, SK Telecom, Shop, Shopify, Stall-Frei, Sumup, Target, Techbookfest, Turnkey, Uber, Visma, Webull, Yahoo, Zitadel, Zoho |
| F23 non-match -> F15,F16 N/A->1 | 11 | Best Buy, Hard Wax, Hyatt, LGTM, Lnk, Marketcircle, Papermark |
| F24 non-match -> F25-F28 N/A->1 | 12 | LGTM, Papermark, Tailscale |

Genuine N/A kept: F07, F11 (no passwords / no SMS-OTP), F22 (no app). After the recodes, remaining N/A by column in V2: {'F07': 84, 'F11': 24, 'F22': 49, 'F28': 2}.

V2-alt: F24–F28 replaced by DEL_LEVEL = number of F24–F28 coded partial or full (0–5). Distribution: {0: 3, 1: 3, 2: 27, 3: 41, 4: 30, 5: 7}.

### H4 site-level check (all 61 recoded sites)

Mean distance to the other 110 sites when structurally-missing factors are dropped (V1) vs coded non-match (V2); rank 1 = most distant. Absolute-scale metrics only. Full table: `tables/t3c_H4_recoded_sites.csv`.

**The 8 weakest sites (F23 or F24 = non-match):**

| site | gower_V1 | gower_V2 | rms_abs_V1 | rms_abs_V2 | rank_gower_V1 | rank_gower_V2 | rank_rms_abs_V1 | rank_rms_abs_V2 | gower_change |
|---|---|---|---|---|---|---|---|---|---|
| Best Buy | 0.3120 | 0.3089 | 0.5431 | 0.5407 | 18.0000 | 21.0000 | 19.0000 | 21.0000 | -0.0031 |
| Hard Wax | 0.2826 | 0.2867 | 0.5211 | 0.5268 | 42.0000 | 37.0000 | 34.0000 | 33.0000 | 0.0042 |
| Hyatt | 0.3028 | 0.2994 | 0.5407 | 0.5379 | 20.0000 | 26.0000 | 20.0000 | 23.0000 | -0.0035 |
| LGTM | 0.5631 | 0.5213 | 0.7453 | 0.7102 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | -0.0418 |
| Lnk | 0.3524 | 0.3458 | 0.5847 | 0.5789 | 7.0000 | 7.0000 | 7.0000 | 7.0000 | -0.0066 |
| Marketcircle | 0.3198 | 0.3210 | 0.5497 | 0.5512 | 14.0000 | 13.0000 | 15.0000 | 16.0000 | 0.0013 |
| Papermark | 0.2949 | 0.3200 | 0.5351 | 0.5508 | 27.0000 | 14.0000 | 25.0000 | 17.0000 | 0.0250 |
| Tailscale | 0.5115 | 0.4845 | 0.7106 | 0.6851 | 2.0000 | 2.0000 | 2.0000 | 2.0000 | -0.0270 |

- Weakest 8: Gower distance to others rises for 3/8 (median change -0.0033).
- Other 53 recoded sites (almost all: F16 N/A→1 because F15 = non-match): rises for 14/53 (median change -0.0018).
- Mechanism: among applicable sites the recoded factors are mostly non-match already (F25 77%, F26 70%, F16 47% non-match), so adding a non-match cell adds agreement with most sites rather than disagreement. Recoding a factor where most applicable sites are full (e.g. F27, 69% implemented) does push a site away; this is the likely reason Papermark moves away (not separately decomposed).
- k=3 average-linkage partition V1 vs V2: ARI = 1.000 (paper metric), 1.000 (Gower).

## 3d. Gower distance

Gower for ordinal codes: mean over co-applicable factors of |x−y|/range, with range = the coding scale's theoretical range (2 for 1–3; 5 for DEL_LEVEL), so the scale is absolute (0 = identical on every co-applicable factor, 1 = opposite extremes on all). No division by the observed max. Matrices: `tables/t3d_gower_*.csv`. Summary in 3f.

## 3e. H5 — what anchors the max

Raw RMS maximum = 1.8064 (theoretical max 2). It is attained by **1 pair(s)**: [('Free Tax USA', 'LGTM')]. Sites appearing in max pairs: {'Free Tax USA': 1, 'LGTM': 1}.

| matrix | mean | median | max |
|---|---|---|---|
| paper metric, all 111 | 0.5665 | 0.5650 | 1.0000 |
| paper metric, 109, NOT re-normalised (still ÷ 111-site max) | 0.5579 | 0.5645 | 0.9386 |
| paper metric, 109 (drop LGTM, Tailscale), re-normalised | 0.5944 | 0.6014 | 1.0000 |
| Gower V0, all 111 | 0.2860 | 0.2800 | 0.8421 |
| Gower V0, 109 | 0.2769 | 0.2708 | 0.7292 |
| Gower V2, all 111 | 0.2767 | 0.2708 | 0.7292 |
| Gower V2, 109 | 0.2682 | 0.2692 | 0.6875 |

Decomposition: dropping the two sites alone moves the mean 0.5665 → 0.5579; re-normalising to the new maximum (1.6956, set by [('Air New Zealand', 'OneLog')]) moves it on to 0.5944.

Leave-one-site-out (re-normalising each time): the paper-metric mean ranges 0.5626–0.5848; removing Free Tax USA moves it most.

## 3f. Headline numbers by variant × metric

`paper` = RMS / observed max (paper); `rms_abs` = RMS / 2 (same metric on an absolute scale); `gower` = Gower (absolute). k=3 average-linkage sizes in each case.

| variant | metric | mean | median | mode_exact | mode_round2 | max | k3_average_sizes | largest_cluster_share_% |
|---|---|---|---|---|---|---|---|---|
| V0 | paper | 0.5665 | 0.5650 | 0.5536 | 0.5100 | 1.0000 | [89, 20, 2] | 80.1802 |
| V0 | rms_abs | 0.5117 | 0.5103 | 0.5000 | 0.4600 | 0.9032 | [89, 20, 2] | 80.1802 |
| V0 | gower | 0.2860 | 0.2800 | 0.2800 | 0.2800 | 0.8421 | [90, 19, 2] | 81.0811 |
| V1 | paper | 0.5748 | 0.5786 | 0.5669 | 0.5300 | 1.0000 | [105, 4, 2] | 94.5946 |
| V1 | rms_abs | 0.5069 | 0.5103 | 0.5000 | 0.4700 | 0.8819 | [105, 4, 2] | 94.5946 |
| V1 | gower | 0.2753 | 0.2692 | 0.2500 | 0.3300 | 0.7778 | [105, 4, 2] | 94.5946 |
| V1b | paper | 0.5609 | 0.5594 | 0.6030 | 0.6000 | 1.0000 | [107, 2, 2] | 96.3964 |
| V1b | rms_abs | 0.5246 | 0.5233 | 0.5641 | 0.5600 | 0.9354 | [107, 2, 2] | 96.3964 |
| V1b | gower | 0.2945 | 0.2857 | 0.3182 | 0.3000 | 0.8750 | [107, 2, 2] | 96.3964 |
| V2 | paper | 0.6001 | 0.6019 | 0.5898 | 0.5900 | 1.0000 | [105, 4, 2] | 94.5946 |
| V2 | rms_abs | 0.5087 | 0.5103 | 0.5000 | 0.5700 | 0.8478 | [105, 4, 2] | 94.5946 |
| V2 | gower | 0.2767 | 0.2708 | 0.2400 | 0.2400 | 0.7292 | [105, 4, 2] | 94.5946 |
| V2-alt | paper | 0.5872 | 0.5891 | 0.5142 | 0.5800 | 1.0000 | [105, 4, 2] | 94.5946 |
| V2-alt | rms_abs | 0.4984 | 0.5000 | 0.4364 | 0.5000 | 0.8488 | [105, 4, 2] | 94.5946 |
| V2-alt | gower | 0.2709 | 0.2591 | 0.2000 | 0.3000 | 0.7450 | [105, 4, 2] | 94.5946 |

**F22 (Mobile-App-Usage) failures:** 23 non-matches = **20.7% of all 111 sites** (the paper's '21%'), but **37.1% of the 62 sites that have an app**. The remaining 49 sites have no app (N/A).

## Interpretation (analyst notes)

See `FINDINGS.md` for the H3–H5 verdicts.
