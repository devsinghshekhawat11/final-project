# 02 — Factor redundancy and rule-derived coding (H1, H2)

## 2a. Pairwise agreement

For every factor pair, on sites where both are applicable: percent agreement, Spearman ρ, Cramér's V, and Cohen's κ (added because raw agreement is inflated when both factors are near-constant). Figure: `figures/t2a_factor_agreement_heatmaps.png`.

Pairs with agreement ≥ 95% (9):

| f1 | f2 | n_both_applicable | pct_agreement | spearman | cramers_v | cohen_kappa |
|---|---|---|---|---|---|---|
| F09 | F10 | 111 | 100.000 | 1.000 | 1.000 | 1.000 |
| F20 | F21 | 111 | 99.099 | 0.974 | 0.983 | 0.972 |
| F08 | F24 | 111 | 98.198 | 0.657 | 0.657 | 0.657 |
| F08 | F12 | 111 | 97.297 | 0.697 | 0.697 | 0.654 |
| F08 | F19 | 111 | 97.297 | 0.395 | 0.395 | 0.387 |
| F19 | F24 | 111 | 97.297 | 0.395 | 0.395 | 0.387 |
| F07 | F11 | 26 | 96.154 | 0.693 | 0.693 | 0.649 |
| F12 | F24 | 111 | 95.495 | 0.452 | 0.452 | 0.424 |
| F23 | F24 | 111 | 95.495 | 0.598 | 0.598 | 0.527 |

Top 10 pairs by Cramér's V:

| f1 | f2 | n_both_applicable | pct_agreement | spearman | cramers_v | cohen_kappa |
|---|---|---|---|---|---|---|
| F09 | F10 | 111 | 100.000 | 1.000 | 1.000 | 1.000 |
| F20 | F21 | 111 | 99.099 | 0.974 | 0.983 | 0.972 |
| F10 | F20 | 111 | 84.685 | 0.969 | 0.971 | 0.534 |
| F09 | F20 | 111 | 84.685 | 0.969 | 0.971 | 0.534 |
| F09 | F21 | 111 | 83.784 | 0.944 | 0.944 | 0.518 |
| F10 | F21 | 111 | 83.784 | 0.944 | 0.944 | 0.518 |
| F13 | F26 | 108 | 87.963 | 0.736 | 0.698 | 0.725 |
| F08 | F12 | 111 | 97.297 | 0.697 | 0.697 | 0.654 |
| F07 | F11 | 26 | 96.154 | 0.693 | 0.693 | 0.649 |
| F08 | F24 | 111 | 98.198 | 0.657 | 0.657 | 0.657 |

## 2b. F09 (HSK-Setup) vs F10 (Cross-Device-Setup)

| F09 | 1 | 3 | All |
|---|---|---|---|
| 1 | 20 | 0 | 20 |
| 3 | 0 | 91 | 91 |
| All | 20 | 91 | 111 |

Agreement: **111/111** sites. Paper cluster x F09: {1: {'Experimental': 0, 'Selective': 20, 'Standard': 0}, 3: {'Experimental': 2, 'Selective': 0, 'Standard': 89}}

## 2c. Rule-derived partials

### F20 vs F10

| F20 (Cross-Device-Usage) | 1 | 3 |
|---|---|---|
| 1 | 4 | 0 |
| 2 | 16 | 1 |
| 3 | 0 | 90 |

- F20 partials: 17; coinciding with F10 non-match: **16**.
- Partials NOT explained by the rule (F10 ≠ non-match): 1 — Minter.
- F10 non-match but F20 not coded partial (rule not applied): 4 — Binance (F20=1), Cash App (F20=1), Lowes (F20=1), OneLog (F20=1).

### F21 vs F09

| F21 (HSK-Usage) | 1 | 3 |
|---|---|---|
| 1 | 4 | 0 |
| 2 | 16 | 2 |
| 3 | 0 | 89 |

- F21 partials: 18; coinciding with F09 non-match: **16**.
- Partials NOT explained by the rule (F09 ≠ non-match): 2 — Crowdin, Minter.
- F09 non-match but F21 not coded partial (rule not applied): 4 — Binance (F21=1), Cash App (F21=1), Lowes (F21=1), OneLog (F21=1).

Joint table (rows F09,F10; columns F20,F21):

| ('F09', '') | ('F10', '') | (1, 1) | (2, 2) | (3, 2) | (3, 3) |
|---|---|---|---|---|---|
| 1 | 1 | 4 | 16 | 0 | 0 |
| 3 | 3 | 0 | 1 | 1 | 89 |

## 2d. Variants

- V1: F09 and F10 agree on 100% of sites -> merged into one column 'F09+F10'.
- V1c (extra diagnostic, not requested): V1 with the merged F09+F10 AND F20, F21 removed, i.e. no roaming-authenticator information at all.
- V1b: V1 with F20 and F21 removed.

## 2e. Paper metric + average linkage + k=3 on each variant

| variant | n_factors | sizes_k3 | ARI_vs_paper | best_jaccard_with_Selective | n_sites_relabelled | relabelled_sites |
|---|---|---|---|---|---|---|
| V0 | 28 | [89, 20, 2] | 1.000 | 1.000 | 0 |  |
| V1 | 27 | [105, 4, 2] | 0.329 | 0.200 | 16 | Best Buy, Free Tax USA, Konami, Link, Lnk, Marketcircle, Marshmallow, Money Forward, Nintendo, PayPal, Pixiv, Shop, Sumup, Syncfusion, Target, Webull |
| V1b | 25 | [107, 2, 2] | 0.237 | 0.165 | 18 | Best Buy, Cash App, Free Tax USA, Konami, Link, Lnk, Lowes, Marketcircle, Marshmallow, Money Forward, Nintendo, PayPal, Pixiv, Shop, Sumup, Syncfusion, Target, Webull |
| V1c | 24 | [108, 2, 1] | 0.124 | 0.185 | 20 | Best Buy, Binance, Cash App, Free Tax USA, Konami, Link, Lnk, Lowes, Marketcircle, Marshmallow, Money Forward, Nintendo, OneLog, PayPal, Pixiv, Shop, Sumup, Syncfusion, Target, Webull |

**V0** — paper cluster (rows) × new k=3 cluster (cols):

| paper | 1 | 2 | 3 |
|---|---|---|---|
| Experimental | 2 | 0 | 0 |
| Selective | 0 | 20 | 0 |
| Standard | 0 | 0 | 89 |

**V1** — paper cluster (rows) × new k=3 cluster (cols):

| paper | 1 | 2 | 3 |
|---|---|---|---|
| Experimental | 2 | 0 | 0 |
| Selective | 0 | 4 | 16 |
| Standard | 0 | 0 | 89 |

**V1b** — paper cluster (rows) × new k=3 cluster (cols):

| paper | 1 | 2 | 3 |
|---|---|---|---|
| Experimental | 2 | 0 | 0 |
| Selective | 0 | 2 | 18 |
| Standard | 0 | 0 | 89 |

**V1c** — paper cluster (rows) × new k=3 cluster (cols):

| paper | 1 | 2 | 3 |
|---|---|---|---|
| Experimental | 2 | 0 | 0 |
| Selective | 0 | 20 | 0 |
| Standard | 0 | 88 | 1 |

## 2f. Decision trees predicting the paper's labels from the 28 factors

| max_depth | train_accuracy | LOO_accuracy | n_misclassified_train |
|---|---|---|---|
| 1.000 | 0.982 | 0.982 | 2.000 |
| 2.000 | 1.000 | 1.000 | 0.000 |
| 3.000 | 1.000 | 1.000 | 0.000 |

Depth 1:
```
|--- F09 <= 2.00
|   |--- class: Selective
|--- F09 >  2.00
|   |--- class: Standard

```

Depth 2:
```
|--- F09 <= 2.00
|   |--- class: Selective
|--- F09 >  2.00
|   |--- F08 <= 2.00
|   |   |--- class: Experimental
|   |--- F08 >  2.00
|   |   |--- class: Standard

```

Depth 3:
```
|--- F09 <= 2.00
|   |--- class: Selective
|--- F09 >  2.00
|   |--- F08 <= 2.00
|   |   |--- class: Experimental
|   |--- F08 >  2.00
|   |   |--- class: Standard

```

**One-rule check (Standard vs Selective, n=109):** 'F09 = non-match → Selective' reproduces the split for 109/109 sites (accuracy 1.000); the same rule on F10: 109/109. F09 and F10 are identical columns, so the tree's choice between them is a tie broken by column order.

## Interpretation (analyst notes)

See `FINDINGS.md` for the verdicts on H1 and H2.
