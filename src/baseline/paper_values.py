"""Values printed in Ramat et al. (SOUPS 2026), used only for side-by-side comparison.

Table 2 (overall implementation rate, %, full + partial, N/A excluded), Table 3 (per cluster), and the
Section 4.3.1 summary statistics. These are the only hand-entered numbers in the project; each is cited
to its location in the paper.
"""
from .factors import IDS

TABLE2 = dict(zip(IDS, [90, 36, 43, 51, 93, 25, 7, 97, 82, 82, 3, 95, 30, 80, 47, 53, 84, 42, 98,
                        96, 96, 63, 93, 97, 23, 30, 69, 91]))
_T3 = """93/90/0 36/35/50 50/20/0 50/65/0 93/95/100 27/10/100 5/20/0 100/95/0 100/0/100 100/0/100 3/6/0
99/85/0 31/25/50 80/90/0 56/11/0 55/50/0 88/65/100 40/60/0 99/100/50 100/80/100 100/80/100 68/42/100
97/85/0 99/100/0 21/35/0 33/15/0 68/75/0 91/90/0""".split()
TABLE3 = {f: tuple(int(v) for v in s.split("/")) for f, s in zip(IDS, _T3)}
TABLE3_AVERAGE = (67, 54, 34)                      # Standard / Selective / Experimental
DISTANCE = {"mode": 0.55, "mean": 0.57, "median": 0.56}  # Sec. 4.3.1, 0-1 scale (÷ observed max)
CLUSTER_SIZES = (89, 20, 2)                        # Standard / Selective / Experimental
LARGEST_CLUSTER_SHARE_PCT = 80                     # "80% of sites follow similar practices"
F22_FAIL_PCT = 21                                  # in-text claim
N_CLUSTERS = 3
