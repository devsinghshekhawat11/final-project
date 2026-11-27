# Questions for the original authors (draft)

We are building on your published data and code (Zenodo 10.5281/zenodo.20709272). The following points came up while reproducing the analysis. We would be grateful for clarification. All values below are read from `analyze.xlsx` and the published outputs.

## 1. F20 / F21 cells that depart from the stated coding rule

Section 4.1.3 states that F20 (Cross-Device-Usage) is a partial match if the site does not support cross-device setup (F10), and F21 (HSK-Usage) is a partial match if the site does not support HSK setup (F09). The following 11 cells in 6 sites depart from that rule as we read it. Could you confirm the intended codes, or describe the observation behind each one?

| # | Site | Factor | Code in data | Related factor | Its code | How it departs from the stated rule |
|---|---|---|---|---|---|---|
| 1 | Binance | F20 | 1 | F10 | 1 | F10 = 1 (not supported) but F20 coded 1, not partial (2) |
| 2 | Cash App | F20 | 1 | F10 | 1 | F10 = 1 (not supported) but F20 coded 1, not partial (2) |
| 3 | Lowes | F20 | 1 | F10 | 1 | F10 = 1 (not supported) but F20 coded 1, not partial (2) |
| 4 | Minter | F20 | 2 | F10 | 3 | F20 coded partial (2) although F10 = 3 (supported) |
| 5 | OneLog | F20 | 1 | F10 | 1 | F10 = 1 (not supported) but F20 coded 1, not partial (2) |
| 6 | Binance | F21 | 1 | F09 | 1 | F09 = 1 (not supported) but F21 coded 1, not partial (2) |
| 7 | Cash App | F21 | 1 | F09 | 1 | F09 = 1 (not supported) but F21 coded 1, not partial (2) |
| 8 | Crowdin | F21 | 2 | F09 | 3 | F21 coded partial (2) although F09 = 3 (supported) |
| 9 | Lowes | F21 | 1 | F09 | 1 | F09 = 1 (not supported) but F21 coded 1, not partial (2) |
| 10 | Minter | F21 | 2 | F09 | 3 | F21 coded partial (2) although F09 = 3 (supported) |
| 11 | OneLog | F21 | 1 | F09 | 1 | F09 = 1 (not supported) but F21 coded 1, not partial (2) |

## 2. Rounding in Table 3

`cluster-analysis.py` rounds per-cluster rates with `math.ceil`. For 12 of the 84 cells this gives a value one point above conventional rounding (for example F01 Standard: 82/89 = 92.13% printed as 93; F03 Standard: 44/89 = 49.44% printed as 50; F04 Standard: 44/89 = 49.44% printed as 50). Was rounding up intended?

## 3. Cells where every site is not applicable

In 6 Table 3 cells every site of the cluster is not applicable (F07 Experimental, F11 Experimental, F25 Experimental, F26 Experimental, F27 Experimental, F28 Experimental). The script prints 0% for these. Were they meant to be shown as undefined, and does the Table 3 'Average' row count them as 0? (The printed averages match the mean of the 28 printed values with these cells as 0.) Which script computes the Average row?

## 4. Software environment

`cluster-analysis.py` begins with `from click import group`. `click` is not listed in `requirements.txt` and does not appear to be used. Can the import be removed, or is a dependency missing? Could you share the package versions used for the paper?

## 5. Evaluation records

- Are per-site evaluation dates available? Passkey implementations change quickly, and dates would allow longitudinal comparison.
- Do screenshots or recordings exist for the evaluated journeys, in particular for the cells in question 1?
- Were both coders' independent codes retained before consensus, so that inter-rater agreement could be reported?
- Section 3.6 states that the evaluation used Windows 11 and Google Chrome. Was any site re-checked on another platform, and were mobile journeys coded with the same factors?

