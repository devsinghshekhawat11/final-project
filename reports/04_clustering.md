# 04 — Clustering validation (H6)

Combinations: (paper metric, V0) = the paper; (Gower, V2) = corrected metric + structural-N/A recode; plus (Gower, V0) and (paper, V2) to separate the effect of the metric from that of the recode. Rows tagged `/109` repeat the analysis with LGTM and Tailscale removed: on the full sample their isolation dominates silhouette, k-selection and the permutation null, hiding whether any other structure exists. Average linkage unless stated. Seeds derived from 20260725.

## 4a. Cophenetic correlation

| combo | linkage | cophenetic_r | note |
|---|---|---|---|
| paper/V0 | average | 0.762 |  |
| paper/V0 | complete | 0.703 |  |
| paper/V0 | single | 0.676 |  |
| paper/V0 | ward(MDS) | 0.584 | Ward on classical-MDS coords; negative-eigenvalue share 0.033 |
| gower/V2 | average | 0.694 |  |
| gower/V2 | complete | 0.563 |  |
| gower/V2 | single | 0.606 |  |
| gower/V2 | ward(MDS) | 0.396 | Ward on classical-MDS coords; negative-eigenvalue share 0.275 |
| gower/V0 | average | 0.759 |  |
| gower/V0 | complete | 0.695 |  |
| gower/V0 | single | 0.687 |  |
| gower/V0 | ward(MDS) | 0.607 | Ward on classical-MDS coords; negative-eigenvalue share 0.282 |
| paper/V2 | average | 0.701 |  |
| paper/V2 | complete | 0.612 |  |
| paper/V2 | single | 0.607 |  |
| paper/V2 | ward(MDS) | 0.447 | Ward on classical-MDS coords; negative-eigenvalue share 0.025 |
| paper/V0/109 | average | 0.723 |  |
| paper/V0/109 | complete | 0.675 |  |
| paper/V0/109 | single | 0.621 |  |
| paper/V0/109 | ward(MDS) | 0.623 | Ward on classical-MDS coords; negative-eigenvalue share 0.032 |
| gower/V2/109 | average | 0.618 |  |
| gower/V2/109 | complete | 0.508 |  |
| gower/V2/109 | single | 0.497 |  |
| gower/V2/109 | ward(MDS) | 0.422 | Ward on classical-MDS coords; negative-eigenvalue share 0.279 |
| paper/V1/109 | average | 0.674 |  |
| paper/V1/109 | complete | 0.447 |  |
| paper/V1/109 | single | 0.565 |  |
| paper/V1/109 | ward(MDS) | 0.451 | Ward on classical-MDS coords; negative-eigenvalue share 0.034 |

## 4b. k selection (k = 2..10)

`gap` = height of the merge that would reduce k → k−1 clusters minus the height of the merge that created the k-cluster partition (the range of cut heights that yields k). Figure: `figures/t4b_k_selection.png`.

| combo | k | silhouette | sizes | gap | cut_low | cut_high |
|---|---|---|---|---|---|---|
| paper/V0 | 2 | 0.3000 | [109, 2] | 0.1480 | 0.6502 | 0.7982 |
| paper/V0 | 3 | 0.2036 | [89, 20, 2] | 0.0397 | 0.6105 | 0.6502 |
| paper/V0 | 4 | 0.1429 | [88, 20, 2, 1] | 0.0074 | 0.6031 | 0.6105 |
| paper/V0 | 5 | 0.1335 | [88, 18, 2, 2, 1] | 0.0030 | 0.6002 | 0.6031 |
| paper/V0 | 6 | 0.1078 | [85, 18, 3, 2, 2, 1] | 0.0304 | 0.5697 | 0.6002 |
| paper/V0 | 7 | 0.0837 | [85, 17, 3, 2, 2, 1, 1] | 0.0005 | 0.5693 | 0.5697 |
| paper/V0 | 8 | 0.0601 | [85, 17, 2, 2, 2, 1, 1, 1] | 0.0094 | 0.5599 | 0.5693 |
| paper/V0 | 9 | 0.0649 | [85, 12, 5, 2, 2, 2, 1, 1, 1] | 0.0097 | 0.5501 | 0.5599 |
| paper/V0 | 10 | 0.0747 | [67, 18, 12, 5, 2, 2, 2, 1, 1, 1] | 0.0026 | 0.5475 | 0.5501 |
| gower/V2 | 2 | 0.4564 | [109, 2] | 0.1099 | 0.3965 | 0.5064 |
| gower/V2 | 3 | 0.3373 | [105, 4, 2] | 0.0660 | 0.3305 | 0.3965 |
| gower/V2 | 4 | 0.1992 | [104, 4, 2, 1] | 0.0401 | 0.2903 | 0.3305 |
| gower/V2 | 5 | 0.1598 | [82, 22, 4, 2, 1] | 0.0132 | 0.2771 | 0.2903 |
| gower/V2 | 6 | 0.1548 | [82, 22, 2, 2, 2, 1] | 0.0046 | 0.2726 | 0.2771 |
| gower/V2 | 7 | 0.1730 | [43, 39, 22, 2, 2, 2, 1] | 0.0076 | 0.2650 | 0.2726 |
| gower/V2 | 8 | 0.1786 | [43, 30, 22, 9, 2, 2, 2, 1] | 0.0032 | 0.2618 | 0.2650 |
| gower/V2 | 9 | 0.1523 | [43, 30, 21, 9, 2, 2, 2, 1, 1] | 0.0054 | 0.2564 | 0.2618 |
| gower/V2 | 10 | 0.1421 | [41, 30, 21, 9, 2, 2, 2, 2, 1, 1] | 0.0003 | 0.2562 | 0.2564 |
| gower/V0 | 2 | 0.4709 | [109, 2] | 0.1587 | 0.3723 | 0.5310 |
| gower/V0 | 3 | 0.3574 | [90, 19, 2] | 0.0481 | 0.3242 | 0.3723 |
| gower/V0 | 4 | 0.3342 | [90, 17, 2, 2] | 0.0112 | 0.3130 | 0.3242 |
| gower/V0 | 5 | 0.2143 | [89, 17, 2, 2, 1] | 0.0031 | 0.3099 | 0.3130 |
| gower/V0 | 6 | 0.1646 | [87, 17, 2, 2, 2, 1] | 0.0113 | 0.2986 | 0.3099 |
| gower/V0 | 7 | 0.1241 | [85, 17, 2, 2, 2, 2, 1] | 0.0264 | 0.2722 | 0.2986 |
| gower/V0 | 8 | 0.1268 | [85, 12, 5, 2, 2, 2, 2, 1] | 0.0100 | 0.2622 | 0.2722 |
| gower/V0 | 9 | 0.1461 | [62, 23, 12, 5, 2, 2, 2, 2, 1] | 0.0040 | 0.2582 | 0.2622 |
| gower/V0 | 10 | 0.1506 | [62, 16, 12, 7, 5, 2, 2, 2, 2, 1] | 0.0117 | 0.2465 | 0.2582 |
| paper/V2 | 2 | 0.2815 | [109, 2] | 0.0946 | 0.7320 | 0.8266 |
| paper/V2 | 3 | 0.2033 | [105, 4, 2] | 0.0786 | 0.6534 | 0.7320 |
| paper/V2 | 4 | 0.1088 | [104, 4, 2, 1] | 0.0415 | 0.6119 | 0.6534 |
| paper/V2 | 5 | 0.0859 | [60, 44, 4, 2, 1] | 0.0000 | 0.6119 | 0.6119 |
| paper/V2 | 6 | 0.0820 | [60, 44, 2, 2, 2, 1] | 0.0069 | 0.6050 | 0.6119 |
| paper/V2 | 7 | 0.0927 | [60, 27, 17, 2, 2, 2, 1] | 0.0031 | 0.6019 | 0.6050 |
| paper/V2 | 8 | 0.1064 | [45, 27, 17, 15, 2, 2, 2, 1] | 0.0074 | 0.5945 | 0.6019 |
| paper/V2 | 9 | 0.1123 | [39, 27, 17, 15, 6, 2, 2, 2, 1] | 0.0136 | 0.5809 | 0.5945 |
| paper/V2 | 10 | 0.1099 | [37, 27, 17, 15, 6, 2, 2, 2, 2, 1] | 0.0111 | 0.5698 | 0.5809 |
| paper/V0/109 | 2 | 0.2018 | [89, 20] | 0.0423 | 0.6504 | 0.6927 |
| paper/V0/109 | 3 | 0.1391 | [88, 20, 1] | 0.0078 | 0.6426 | 0.6504 |
| paper/V0/109 | 4 | 0.1291 | [88, 18, 2, 1] | 0.0032 | 0.6394 | 0.6426 |
| paper/V0/109 | 5 | 0.1030 | [85, 18, 3, 2, 1] | 0.0324 | 0.6070 | 0.6394 |
| paper/V0/109 | 6 | 0.0784 | [85, 17, 3, 2, 1, 1] | 0.0005 | 0.6065 | 0.6070 |
| paper/V0/109 | 7 | 0.0548 | [85, 17, 2, 2, 1, 1, 1] | 0.0100 | 0.5965 | 0.6065 |
| paper/V0/109 | 8 | 0.0597 | [85, 12, 5, 2, 2, 1, 1, 1] | 0.0104 | 0.5861 | 0.5965 |
| paper/V0/109 | 9 | 0.0697 | [67, 18, 12, 5, 2, 2, 1, 1, 1] | 0.0028 | 0.5833 | 0.5861 |
| paper/V0/109 | 10 | 0.0813 | [60, 18, 12, 7, 5, 2, 2, 1, 1, 1] | 0.0088 | 0.5745 | 0.5833 |
| gower/V2/109 | 2 | 0.3389 | [105, 4] | 0.0660 | 0.3305 | 0.3965 |
| gower/V2/109 | 3 | 0.1924 | [104, 4, 1] | 0.0401 | 0.2903 | 0.3305 |
| gower/V2/109 | 4 | 0.1517 | [82, 22, 4, 1] | 0.0132 | 0.2771 | 0.2903 |
| gower/V2/109 | 5 | 0.1466 | [82, 22, 2, 2, 1] | 0.0046 | 0.2726 | 0.2771 |
| gower/V2/109 | 6 | 0.1653 | [43, 39, 22, 2, 2, 1] | 0.0076 | 0.2650 | 0.2726 |
| gower/V2/109 | 7 | 0.1707 | [43, 30, 22, 9, 2, 2, 1] | 0.0032 | 0.2618 | 0.2650 |
| gower/V2/109 | 8 | 0.1440 | [43, 30, 21, 9, 2, 2, 1, 1] | 0.0054 | 0.2564 | 0.2618 |
| gower/V2/109 | 9 | 0.1325 | [41, 30, 21, 9, 2, 2, 2, 1, 1] | 0.0003 | 0.2562 | 0.2564 |
| gower/V2/109 | 10 | 0.1309 | [41, 27, 21, 9, 3, 2, 2, 2, 1, 1] | 0.0119 | 0.2443 | 0.2562 |
| paper/V1/109 | 2 | 0.2153 | [105, 4] | 0.0852 | 0.6592 | 0.7444 |
| paper/V1/109 | 3 | 0.1177 | [102, 4, 3] | 0.0268 | 0.6323 | 0.6592 |
| paper/V1/109 | 4 | 0.0955 | [90, 12, 4, 3] | 0.0026 | 0.6298 | 0.6323 |
| paper/V1/109 | 5 | 0.0941 | [90, 12, 3, 2, 2] | 0.0057 | 0.6241 | 0.6298 |
| paper/V1/109 | 6 | 0.0681 | [90, 11, 3, 2, 2, 1] | 0.0002 | 0.6239 | 0.6241 |
| paper/V1/109 | 7 | 0.0524 | [90, 11, 2, 2, 2, 1, 1] | 0.0155 | 0.6084 | 0.6239 |
| paper/V1/109 | 8 | 0.0740 | [64, 26, 11, 2, 2, 2, 1, 1] | 0.0131 | 0.5953 | 0.6084 |
| paper/V1/109 | 9 | 0.0788 | [58, 26, 11, 6, 2, 2, 2, 1, 1] | 0.0240 | 0.5713 | 0.5953 |
| paper/V1/109 | 10 | 0.0798 | [51, 26, 11, 7, 6, 2, 2, 2, 1, 1] | 0.0029 | 0.5684 | 0.5713 |

- **paper/V0**: best k by silhouette = 2 (s = 0.300); best k by merge gap = 2; k = 3 silhouette = 0.204, k = 3 gap = 0.0397.
- **gower/V2**: best k by silhouette = 2 (s = 0.456); best k by merge gap = 2; k = 3 silhouette = 0.337, k = 3 gap = 0.0660.
- **gower/V0**: best k by silhouette = 2 (s = 0.471); best k by merge gap = 2; k = 3 silhouette = 0.357, k = 3 gap = 0.0481.
- **paper/V2**: best k by silhouette = 2 (s = 0.282); best k by merge gap = 2; k = 3 silhouette = 0.203, k = 3 gap = 0.0786.
- **paper/V0/109**: best k by silhouette = 2 (s = 0.202); best k by merge gap = 2; k = 3 silhouette = 0.139, k = 3 gap = 0.0078.
- **gower/V2/109**: best k by silhouette = 2 (s = 0.339); best k by merge gap = 2; k = 3 silhouette = 0.192, k = 3 gap = 0.0401.
- **paper/V1/109**: best k by silhouette = 2 (s = 0.215); best k by merge gap = 2; k = 3 silhouette = 0.118, k = 3 gap = 0.0268.

## 4c. Linkage sensitivity (ARI)

| combo | pair | ARI_k3 | ARI_k_best_sil | k_best_sil |
|---|---|---|---|---|
| paper/V0 | average vs complete | 0.959 | 1.000 | 2 |
| paper/V0 | average vs single | 0.190 | 1.000 | 2 |
| paper/V0 | average vs ward(MDS) | 0.372 | -0.027 | 2 |
| paper/V0 | complete vs single | 0.200 | 1.000 | 2 |
| paper/V0 | complete vs ward(MDS) | 0.385 | -0.027 | 2 |
| paper/V0 | single vs ward(MDS) | 0.015 | -0.027 | 2 |
| paper/V0 | average vs paper labels | 1.000 | 0.141 | 2 |
| paper/V0 | complete vs paper labels | 0.959 | 0.141 | 2 |
| paper/V0 | single vs paper labels | 0.190 | 0.141 | 2 |
| paper/V0 | ward(MDS) vs paper labels | 0.372 | 0.889 | 2 |
| gower/V2 | average vs complete | 1.000 | 1.000 | 2 |
| gower/V2 | average vs single | 0.645 | 1.000 | 2 |
| gower/V2 | average vs ward(MDS) | -0.026 | 0.009 | 2 |
| gower/V2 | complete vs single | 0.645 | 1.000 | 2 |
| gower/V2 | complete vs ward(MDS) | -0.026 | 0.009 | 2 |
| gower/V2 | single vs ward(MDS) | -0.015 | 0.009 | 2 |
| gower/V2 | average vs paper labels | 0.329 | 0.141 | 2 |
| gower/V2 | complete vs paper labels | 0.329 | 0.141 | 2 |
| gower/V2 | single vs paper labels | 0.190 | 0.141 | 2 |
| gower/V2 | ward(MDS) vs paper labels | 0.010 | 0.002 | 2 |
| gower/V0 | average vs complete | 1.000 | 1.000 | 2 |
| gower/V0 | average vs single | 0.200 | 1.000 | 2 |
| gower/V0 | average vs ward(MDS) | 0.352 | -0.026 | 2 |
| gower/V0 | complete vs single | 0.200 | 1.000 | 2 |
| gower/V0 | complete vs ward(MDS) | 0.352 | -0.026 | 2 |
| gower/V0 | single vs ward(MDS) | 0.005 | -0.026 | 2 |
| gower/V0 | average vs paper labels | 0.959 | 0.141 | 2 |
| gower/V0 | complete vs paper labels | 0.959 | 0.141 | 2 |
| gower/V0 | single vs paper labels | 0.190 | 0.141 | 2 |
| gower/V0 | ward(MDS) vs paper labels | 0.380 | 0.932 | 2 |
| paper/V2 | average vs complete | 1.000 | 1.000 | 2 |
| paper/V2 | average vs single | 0.645 | 1.000 | 2 |
| paper/V2 | average vs ward(MDS) | 0.014 | -0.005 | 2 |
| paper/V2 | complete vs single | 0.645 | 1.000 | 2 |
| paper/V2 | complete vs ward(MDS) | 0.014 | -0.005 | 2 |
| paper/V2 | single vs ward(MDS) | 0.005 | -0.005 | 2 |
| paper/V2 | average vs paper labels | 0.329 | 0.141 | 2 |
| paper/V2 | complete vs paper labels | 0.329 | 0.141 | 2 |
| paper/V2 | single vs paper labels | 0.190 | 0.141 | 2 |
| paper/V2 | ward(MDS) vs paper labels | 0.157 | 0.041 | 2 |
| paper/V0/109 | average vs complete | 0.502 | 0.956 | 2 |
| paper/V0/109 | average vs single | 0.113 | 0.062 | 2 |
| paper/V0/109 | average vs ward(MDS) | 0.404 | 0.956 | 2 |
| paper/V0/109 | complete vs single | 0.039 | 0.067 | 2 |
| paper/V0/109 | complete vs ward(MDS) | 0.309 | 1.000 | 2 |
| paper/V0/109 | single vs ward(MDS) | 0.030 | 0.067 | 2 |
| paper/V0/109 | average vs paper labels | 0.965 | 1.000 | 2 |
| paper/V0/109 | complete vs paper labels | 0.488 | 0.956 | 2 |
| paper/V0/109 | single vs paper labels | 0.121 | 0.062 | 2 |
| paper/V0/109 | ward(MDS) vs paper labels | 0.416 | 0.956 | 2 |
| gower/V2/109 | average vs complete | 0.178 | 1.000 | 2 |
| gower/V2/109 | average vs single | 0.550 | 0.380 | 2 |
| gower/V2/109 | average vs ward(MDS) | 0.009 | -0.014 | 2 |
| gower/V2/109 | complete vs single | 0.058 | 0.380 | 2 |
| gower/V2/109 | complete vs ward(MDS) | 0.116 | -0.014 | 2 |
| gower/V2/109 | single vs ward(MDS) | -0.001 | -0.004 | 2 |
| gower/V2/109 | average vs paper labels | 0.215 | 0.235 | 2 |
| gower/V2/109 | complete vs paper labels | 0.032 | 0.235 | 2 |
| gower/V2/109 | single vs paper labels | 0.046 | 0.062 | 2 |
| gower/V2/109 | ward(MDS) vs paper labels | 0.162 | 0.011 | 2 |
| paper/V1/109 | average vs complete | 0.116 | 0.008 | 2 |
| paper/V1/109 | average vs single | 0.227 | 0.380 | 2 |
| paper/V1/109 | average vs ward(MDS) | 0.043 | 0.021 | 2 |
| paper/V1/109 | complete vs single | 0.030 | 0.001 | 2 |
| paper/V1/109 | complete vs ward(MDS) | 0.106 | -0.008 | 2 |
| paper/V1/109 | single vs ward(MDS) | 0.012 | 0.004 | 2 |
| paper/V1/109 | average vs paper labels | 0.245 | 0.235 | 2 |
| paper/V1/109 | complete vs paper labels | 0.106 | 0.019 | 2 |
| paper/V1/109 | single vs paper labels | 0.062 | 0.062 | 2 |
| paper/V1/109 | ward(MDS) vs paper labels | 0.273 | 0.147 | 2 |

## 4d. Bootstrap stability (500 resamples, Hennig-style Jaccard on the unique resampled sites)

| combo | k | cluster | size | mean_jaccard | n_boot_present | verdict |
|---|---|---|---|---|---|---|
| paper/V0 | 2 | 1 | 109 | 0.982 | 500 | stable |
| paper/V0 | 2 | 2 | 2 | 1.000 | 441 | stable |
| paper/V0 | 3 | 1 | 89 | 0.981 | 500 | stable |
| paper/V0 | 3 | 2 | 20 | 0.912 | 500 | stable |
| paper/V0 | 3 | 3 | 2 | 1.000 | 434 | stable |
| gower/V2 | 2 | 1 | 109 | 0.993 | 500 | stable |
| gower/V2 | 2 | 2 | 2 | 0.971 | 431 | stable |
| gower/V2 | 3 | 1 | 105 | 0.989 | 500 | stable |
| gower/V2 | 3 | 2 | 4 | 0.933 | 495 | stable |
| gower/V2 | 3 | 3 | 2 | 0.991 | 444 | stable |
| gower/V0 | 2 | 1 | 109 | 0.976 | 500 | stable |
| gower/V0 | 2 | 2 | 2 | 0.979 | 428 | stable |
| gower/V0 | 3 | 1 | 90 | 0.972 | 500 | stable |
| gower/V0 | 3 | 2 | 19 | 0.858 | 500 | stable |
| gower/V0 | 3 | 3 | 2 | 0.988 | 429 | stable |
| paper/V2 | 2 | 1 | 109 | 0.994 | 500 | stable |
| paper/V2 | 2 | 2 | 2 | 0.972 | 434 | stable |
| paper/V2 | 3 | 1 | 105 | 0.987 | 500 | stable |
| paper/V2 | 3 | 2 | 4 | 0.953 | 490 | stable |
| paper/V2 | 3 | 3 | 2 | 0.984 | 428 | stable |
| paper/V0/109 | 2 | 1 | 89 | 0.977 | 500 | stable |
| paper/V0/109 | 2 | 2 | 20 | 0.891 | 500 | stable |
| paper/V0/109 | 3 | 1 | 88 | 0.970 | 500 | stable |
| paper/V0/109 | 3 | 2 | 20 | 0.880 | 500 | stable |
| paper/V0/109 | 3 | 3 | 1 | 0.188 | 305 | unstable |
| gower/V2/109 | 2 | 1 | 105 | 0.997 | 500 | stable |
| gower/V2/109 | 2 | 2 | 4 | 0.960 | 496 | stable |
| gower/V2/109 | 3 | 1 | 104 | 0.936 | 500 | stable |
| gower/V2/109 | 3 | 2 | 4 | 0.902 | 497 | stable |
| gower/V2/109 | 3 | 3 | 1 | 0.353 | 306 | unstable |
| paper/V1/109 | 2 | 1 | 105 | 0.997 | 500 | stable |
| paper/V1/109 | 2 | 2 | 4 | 0.951 | 493 | stable |
| paper/V1/109 | 3 | 1 | 102 | 0.953 | 500 | stable |
| paper/V1/109 | 3 | 2 | 4 | 0.903 | 495 | stable |
| paper/V1/109 | 3 | 3 | 3 | 0.307 | 479 | unstable |

## 4e. Permutation null for silhouette (500 column-wise shuffles)

| combo | test | observed | null_mean | null_95% | p_one_sided |
|---|---|---|---|---|---|
| paper/V0 | silhouette at k=2 (best k) | 0.3000 | 0.1416 | 0.1896 | 0.0020 |
| paper/V0 | silhouette at k=3 | 0.2036 | 0.0868 | 0.1239 | 0.0020 |
| paper/V0 | max silhouette over k=2..10 (null also maximised) | 0.3000 | 0.1416 | 0.1896 | 0.0020 |
| gower/V2 | silhouette at k=2 (best k) | 0.4564 | 0.2433 | 0.3281 | 0.0020 |
| gower/V2 | silhouette at k=3 | 0.3373 | 0.1517 | 0.2161 | 0.0020 |
| gower/V2 | max silhouette over k=2..10 (null also maximised) | 0.4564 | 0.2433 | 0.3281 | 0.0020 |
| gower/V0 | silhouette at k=2 (best k) | 0.4709 | 0.2390 | 0.3227 | 0.0020 |
| gower/V0 | silhouette at k=3 | 0.3574 | 0.1469 | 0.2041 | 0.0020 |
| gower/V0 | max silhouette over k=2..10 (null also maximised) | 0.4709 | 0.2390 | 0.3227 | 0.0020 |
| paper/V2 | silhouette at k=2 (best k) | 0.2815 | 0.1441 | 0.1936 | 0.0020 |
| paper/V2 | silhouette at k=3 | 0.2033 | 0.0893 | 0.1307 | 0.0020 |
| paper/V2 | max silhouette over k=2..10 (null also maximised) | 0.2815 | 0.1441 | 0.1936 | 0.0020 |
| paper/V0/109 | silhouette at k=2 (best k) | 0.2018 | 0.1375 | 0.1927 | 0.0279 |
| paper/V0/109 | silhouette at k=3 | 0.1391 | 0.0840 | 0.1207 | 0.0140 |
| paper/V0/109 | max silhouette over k=2..10 (null also maximised) | 0.2018 | 0.1375 | 0.1927 | 0.0279 |
| gower/V2/109 | silhouette at k=2 (best k) | 0.3389 | 0.2401 | 0.3229 | 0.0299 |
| gower/V2/109 | silhouette at k=3 | 0.1924 | 0.1471 | 0.2148 | 0.1377 |
| gower/V2/109 | max silhouette over k=2..10 (null also maximised) | 0.3389 | 0.2401 | 0.3229 | 0.0299 |
| paper/V1/109 | silhouette at k=2 (best k) | 0.2153 | 0.1483 | 0.2000 | 0.0240 |
| paper/V1/109 | silhouette at k=3 | 0.1177 | 0.0901 | 0.1321 | 0.1337 |
| paper/V1/109 | max silhouette over k=2..10 (null also maximised) | 0.2153 | 0.1483 | 0.2000 | 0.0240 |

## 4f. Outliers and small branches

Top merges of each tree:

| combo | height | size_a | size_b | smaller_side |
|---|---|---|---|---|
| paper/V0 | 0.7982 | 2 | 109 | LGTM, Tailscale |
| paper/V0 | 0.6502 | 20 | 89 | 20 sites |
| paper/V0 | 0.6105 | 1 | 88 | LinkedIn |
| paper/V0 | 0.6031 | 2 | 18 | Binance, OneLog |
| paper/V0 | 0.6002 | 85 | 3 | SK Telecom, Techbookfest, Turnkey |
| paper/V0 | 0.5697 | 1 | 17 | Webull |
| paper/V0 | 0.5693 | 1 | 2 | Turnkey |
| paper/V0 | 0.5599 | 12 | 5 | Cash App, Link, Lowes, Shop, Syncfusion |
| gower/V2 | 0.5064 | 2 | 109 | LGTM, Tailscale |
| gower/V2 | 0.3965 | 4 | 105 | Binance, Cash App, Lowes, OneLog |
| gower/V2 | 0.3305 | 1 | 104 | SK Telecom |
| gower/V2 | 0.2903 | 22 | 82 | 22 sites |
| gower/V2 | 0.2771 | 2 | 2 | Cash App, Lowes |
| gower/V2 | 0.2726 | 43 | 39 | 39 sites |
| gower/V2 | 0.2650 | 9 | 30 | 9 sites |
| gower/V2 | 0.2618 | 1 | 21 | LinkedIn |
| gower/V0 | 0.5310 | 2 | 109 | LGTM, Tailscale |
| gower/V0 | 0.3723 | 90 | 19 | 19 sites |
| gower/V0 | 0.3242 | 2 | 17 | Binance, OneLog |
| gower/V0 | 0.3130 | 1 | 89 | LinkedIn |
| gower/V0 | 0.3099 | 2 | 87 | SK Telecom, Techbookfest |
| gower/V0 | 0.2986 | 2 | 85 | Netfiles, Webull |
| gower/V0 | 0.2722 | 12 | 5 | Cash App, Link, Lowes, Shop, Syncfusion |
| gower/V0 | 0.2622 | 62 | 23 | 23 sites |
| paper/V2 | 0.8266 | 2 | 109 | LGTM, Tailscale |
| paper/V2 | 0.7320 | 4 | 105 | Binance, Cash App, Lowes, OneLog |
| paper/V2 | 0.6534 | 1 | 104 | SK Telecom |
| paper/V2 | 0.6119 | 60 | 44 | 44 sites |
| paper/V2 | 0.6119 | 2 | 2 | Cash App, Lowes |
| paper/V2 | 0.6050 | 27 | 17 | 17 sites |
| paper/V2 | 0.6019 | 15 | 45 | 15 sites |
| paper/V2 | 0.5945 | 6 | 39 | Corbado, Hanko.io, Hard Wax, Passage, Porkbun, Station Drivers |
| paper/V0/109 | 0.6927 | 20 | 89 | 20 sites |
| paper/V0/109 | 0.6504 | 1 | 88 | LinkedIn |
| paper/V0/109 | 0.6426 | 2 | 18 | Binance, OneLog |
| paper/V0/109 | 0.6394 | 85 | 3 | SK Telecom, Techbookfest, Turnkey |
| paper/V0/109 | 0.6070 | 1 | 17 | Webull |
| paper/V0/109 | 0.6065 | 1 | 2 | Turnkey |
| paper/V0/109 | 0.5965 | 12 | 5 | Cash App, Link, Lowes, Shop, Syncfusion |
| paper/V0/109 | 0.5861 | 18 | 67 | 18 sites |
| gower/V2/109 | 0.3965 | 4 | 105 | Binance, Cash App, Lowes, OneLog |
| gower/V2/109 | 0.3305 | 1 | 104 | SK Telecom |
| gower/V2/109 | 0.2903 | 22 | 82 | 22 sites |
| gower/V2/109 | 0.2771 | 2 | 2 | Cash App, Lowes |
| gower/V2/109 | 0.2726 | 43 | 39 | 39 sites |
| gower/V2/109 | 0.2650 | 9 | 30 | 9 sites |
| gower/V2/109 | 0.2618 | 1 | 21 | LinkedIn |
| gower/V2/109 | 0.2564 | 2 | 41 | Shop, Techbookfest |
| paper/V1/109 | 0.7444 | 4 | 105 | Binance, Cash App, Lowes, OneLog |
| paper/V1/109 | 0.6592 | 3 | 102 | Shop, SK Telecom, Techbookfest |
| paper/V1/109 | 0.6323 | 90 | 12 | 12 sites |
| paper/V1/109 | 0.6298 | 2 | 2 | Cash App, Lowes |
| paper/V1/109 | 0.6241 | 1 | 11 | LinkedIn |
| paper/V1/109 | 0.6239 | 1 | 2 | SK Telecom |
| paper/V1/109 | 0.6084 | 26 | 64 | 26 sites |
| paper/V1/109 | 0.5953 | 6 | 58 | Corbado, Hanko.io, Hard Wax, Passage, Porkbun, Station Drivers |

Named branches:

| combo | group | smallest_subtree_size | subtree_members | formed_at_height | joins_rest_at_height | joins_branch_of_size |
|---|---|---|---|---|---|---|
| paper/V0 | LinkedIn | 1 | LinkedIn | 0.0000 | 0.6105 | 88 |
| paper/V0 | Turnkey+SK Telecom+Techbookfest | 3 | SK Telecom, Techbookfest, Turnkey | 0.5693 | 0.6002 | 85 |
| paper/V0 | Binance+OneLog | 2 | Binance, OneLog | 0.5074 | 0.6031 | 18 |
| paper/V0 | LGTM+Tailscale | 2 | LGTM, Tailscale | 0.4399 | 0.7982 | 109 |
| gower/V2 | LinkedIn | 1 | LinkedIn | 0.0000 | 0.2618 | 21 |
| gower/V2 | Turnkey+SK Telecom+Techbookfest | 105 | 105 sites | 0.3305 | 0.3965 | 4 |
| gower/V2 | Binance+OneLog | 2 | Binance, OneLog | 0.2200 | 0.2771 | 2 |
| gower/V2 | LGTM+Tailscale | 2 | LGTM, Tailscale | 0.1250 | 0.5064 | 109 |
| gower/V0 | LinkedIn | 1 | LinkedIn | 0.0000 | 0.3130 | 89 |
| gower/V0 | Turnkey+SK Telecom+Techbookfest | 89 | 89 sites | 0.3099 | 0.3130 | 1 |
| gower/V0 | Binance+OneLog | 2 | Binance, OneLog | 0.2200 | 0.3242 | 17 |
| gower/V0 | LGTM+Tailscale | 2 | LGTM, Tailscale | 0.1579 | 0.5310 | 109 |
| paper/V2 | LinkedIn | 1 | LinkedIn | 0.0000 | 0.5304 | 4 |
| paper/V2 | Turnkey+SK Telecom+Techbookfest | 105 | 105 sites | 0.6534 | 0.7320 | 4 |
| paper/V2 | Binance+OneLog | 2 | Binance, OneLog | 0.5405 | 0.6119 | 2 |
| paper/V2 | LGTM+Tailscale | 2 | LGTM, Tailscale | 0.4170 | 0.8266 | 109 |
| paper/V0/109 | LinkedIn | 1 | LinkedIn | 0.0000 | 0.6504 | 88 |
| paper/V0/109 | Turnkey+SK Telecom+Techbookfest | 3 | SK Telecom, Techbookfest, Turnkey | 0.6065 | 0.6394 | 85 |
| paper/V0/109 | Binance+OneLog | 2 | Binance, OneLog | 0.5405 | 0.6426 | 18 |
| gower/V2/109 | LinkedIn | 1 | LinkedIn | 0.0000 | 0.2618 | 21 |
| gower/V2/109 | Turnkey+SK Telecom+Techbookfest | 105 | 105 sites | 0.3305 | 0.3965 | 4 |
| gower/V2/109 | Binance+OneLog | 2 | Binance, OneLog | 0.2200 | 0.2771 | 2 |
| paper/V1/109 | LinkedIn | 1 | LinkedIn | 0.0000 | 0.6241 | 11 |
| paper/V1/109 | Turnkey+SK Telecom+Techbookfest | 105 | 105 sites | 0.6592 | 0.7444 | 4 |
| paper/V1/109 | Binance+OneLog | 2 | Binance, OneLog | 0.5564 | 0.6298 | 2 |

Sites whose mean distance to their own k=3 cluster exceeds that cluster's 95th percentile:

| combo | cluster | site | avg_dist_own | p95 | note |
|---|---|---|---|---|---|
| paper/V0 | 1 | Air New Zealand | 0.5921 | 0.5906 |  |
| paper/V0 | 1 | LinkedIn | 0.6105 | 0.5906 |  |
| paper/V0 | 1 | SK Telecom | 0.5966 | 0.5906 |  |
| paper/V0 | 1 | Techbookfest | 0.5921 | 0.5906 |  |
| paper/V0 | 1 | Turnkey | 0.6095 | 0.5906 |  |
| paper/V0 | 2 | OneLog | 0.6366 | 0.5874 |  |
| paper/V0 | 3 | LGTM, Tailscale |  |  | cluster of size 2 |
| gower/V2 | 1 | LinkedIn | 0.3195 | 0.3175 |  |
| gower/V2 | 1 | Lnk | 0.3418 | 0.3175 |  |
| gower/V2 | 1 | Papermark | 0.3178 | 0.3175 |  |
| gower/V2 | 1 | SK Telecom | 0.3305 | 0.3175 |  |
| gower/V2 | 1 | Turnkey | 0.3384 | 0.3175 |  |
| gower/V2 | 1 | Vault Vision | 0.3365 | 0.3175 |  |
| gower/V2 | 2 | Lowes | 0.2798 | 0.2792 |  |
| gower/V2 | 3 | LGTM, Tailscale |  |  | cluster of size 2 |
| gower/V0 | 1 | LinkedIn | 0.3130 | 0.3014 |  |
| gower/V0 | 1 | SK Telecom | 0.3162 | 0.3014 |  |
| gower/V0 | 1 | Techbookfest | 0.3020 | 0.3014 |  |
| gower/V0 | 1 | Turnkey | 0.3129 | 0.3014 |  |
| gower/V0 | 1 | Webull | 0.3616 | 0.3014 |  |
| gower/V0 | 2 | OneLog | 0.3594 | 0.2989 |  |
| gower/V0 | 3 | LGTM, Tailscale |  |  | cluster of size 2 |
| paper/V2 | 1 | LinkedIn | 0.6576 | 0.6485 |  |
| paper/V2 | 1 | Lnk | 0.6788 | 0.6485 |  |
| paper/V2 | 1 | Shop | 0.6487 | 0.6485 |  |
| paper/V2 | 1 | SK Telecom | 0.6534 | 0.6485 |  |
| paper/V2 | 1 | Turnkey | 0.6764 | 0.6485 |  |
| paper/V2 | 1 | Vault Vision | 0.6732 | 0.6485 |  |
| paper/V2 | 2 | Lowes | 0.6152 | 0.6134 |  |
| paper/V2 | 3 | LGTM, Tailscale |  |  | cluster of size 2 |
| paper/V0/109 | 1 | Air New Zealand | 0.6320 | 0.6254 |  |
| paper/V0/109 | 1 | PlayStation | 0.6258 | 0.6254 |  |
| paper/V0/109 | 1 | SK Telecom | 0.6349 | 0.6254 |  |
| paper/V0/109 | 1 | Techbookfest | 0.6313 | 0.6254 |  |
| paper/V0/109 | 1 | Turnkey | 0.6485 | 0.6254 |  |
| paper/V0/109 | 2 | OneLog | 0.6782 | 0.6258 |  |
| paper/V0/109 | 3 | LinkedIn |  |  | cluster of size 1 |
| gower/V2/109 | 1 | LinkedIn | 0.3189 | 0.3161 |  |
| gower/V2/109 | 1 | Lnk | 0.3407 | 0.3161 |  |
| gower/V2/109 | 1 | Marketcircle | 0.3162 | 0.3161 |  |
| gower/V2/109 | 1 | Papermark | 0.3174 | 0.3161 |  |
| gower/V2/109 | 1 | Turnkey | 0.3392 | 0.3161 |  |
| gower/V2/109 | 1 | Vault Vision | 0.3361 | 0.3161 |  |
| gower/V2/109 | 2 | Lowes | 0.2798 | 0.2792 |  |
| gower/V2/109 | 3 | SK Telecom |  |  | cluster of size 1 |
| paper/V1/109 | 1 | Air New Zealand | 0.6500 | 0.6446 |  |
| paper/V1/109 | 1 | LinkedIn | 0.6660 | 0.6446 |  |
| paper/V1/109 | 1 | Lnk | 0.6883 | 0.6446 |  |
| paper/V1/109 | 1 | Marketcircle | 0.6451 | 0.6446 |  |
| paper/V1/109 | 1 | Turnkey | 0.6867 | 0.6446 |  |
| paper/V1/109 | 1 | Vault Vision | 0.6620 | 0.6446 |  |
| paper/V1/109 | 2 | Lowes | 0.6330 | 0.6312 |  |

## 4g. Cluster profiles

### gower/V2/109, k = 2 (best-supported: max silhouette and max merge gap)

Sizes: {1: 105, 2: 4}. Cross-tab with the paper's labels:

| paper_cluster | 1 | 2 |
|---|---|---|
| Selective | 16 | 4 |
| Standard | 89 | 0 |

Most distinguishing factors (implementation rate, i.e. partial or full, inside vs outside the cluster, %):

- **C1 — Main group** (n=105): F20 Cross-Device-Usage 100 vs 0; F21 HSK-Usage 100 vs 0; F10 Cross-Device-Setup 85 vs 0; F09 HSK-Setup 85 vs 0; F22 Mobile-App-Usage 66 vs 0; F15 Update-Option 49 vs 0
- **C2 — Lacks Cross-Device-Usage, HSK-Usage, Cross-Device-Setup** (n=4): F20 Cross-Device-Usage 0 vs 100; F21 HSK-Usage 0 vs 100; F10 Cross-Device-Setup 0 vs 85; F09 HSK-Setup 0 vs 85; F22 Mobile-App-Usage 0 vs 66; F15 Update-Option 0 vs 49. Members: Binance, Cash App, Lowes, OneLog

Full profile (full/partial/non/N-A %): `tables/t4g_cluster_profile_best_k2.csv`; figure `figures/t4g_cluster_profile_best_k2.png`.

### gower/V2/109, k = 3 (comparison with the paper’s k)

Sizes: {1: 104, 2: 4, 3: 1}. Cross-tab with the paper's labels:

| paper_cluster | 1 | 2 | 3 |
|---|---|---|---|
| Selective | 16 | 4 | 0 |
| Standard | 88 | 0 | 1 |

Most distinguishing factors (implementation rate, i.e. partial or full, inside vs outside the cluster, %):

- **C1 — Main group** (n=104): F20 Cross-Device-Usage 100 vs 20; F21 HSK-Usage 100 vs 20; F22 Mobile-App-Usage 66 vs 0; F09 HSK-Setup 85 vs 20; F10 Cross-Device-Setup 85 vs 20; F15 Update-Option 50 vs 0
- **C2 — Lacks Cross-Device-Usage, HSK-Usage, Cross-Device-Setup** (n=4): F20 Cross-Device-Usage 0 vs 100; F21 HSK-Usage 0 vs 100; F10 Cross-Device-Setup 0 vs 85; F09 HSK-Setup 0 vs 85; F22 Mobile-App-Usage 0 vs 66; F15 Update-Option 0 vs 49. Members: Binance, Cash App, Lowes, OneLog
- **C3 — Lacks Fallback-Authentication, Setup-Notification** (n=1): F19 Fallback-Authentication 0 vs 100; F14 Setup-Notification 0 vs 82; F06 Registration-Setup 100 vs 23; F26 Deletion-Authentication 100 vs 29; F02 Priority 100 vs 35; F18 Autofill-Feature 100 vs 43. Members: SK Telecom

Full profile (full/partial/non/N-A %): `tables/t4g_cluster_profile_k3_k3.csv`; figure `figures/t4g_cluster_profile_k3_k3.png`.

## Interpretation (analyst notes)

See `FINDINGS.md` for the H6 verdict.
