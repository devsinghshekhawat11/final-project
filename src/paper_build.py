"""Build the IEEE-style paper (paper/paper.html -> paper/paper.pdf via headless Microsoft Edge).

Every number in the paper is read from a generated file (baseline/work, baseline/data, variation,
tables) or from src/baseline/paper_values.py (the original paper's printed values).
"""
from __future__ import annotations

import ast
import re
import base64
import html
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from baseline import config
from baseline import paper_values as PV
from baseline.data import load_baseline
from baseline.factors import NAME, STAGE, STAGE_ORDER
from baseline.metrics import rms_distance

ROOT = config.PROJECT_ROOT
W, A, T1, VAR = config.WORK_DIR, config.ASSETS_DIR, ROOT / "tables", ROOT / "variation"
OUT = ROOT / "paper"
EDGE = [Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"),
        Path(r"C:\Program Files\Microsoft\Edge\Application\msedge.exe")]


def esc(s):
    return html.escape(str(s))


def f2(x):
    return f"{x:.2f}"


def f3(x):
    return f"{x:.3f}"


def pct(x):
    return f"{x:.0f}%"


def pval(p):
    return "&lt; 0.001" if p < 0.001 else f"{p:.3f}"


def img(path):
    return "data:image/png;base64," + base64.b64encode(Path(path).read_bytes()).decode()


def fid(f):
    return f.replace("_", "+")


# ------------------------------------------------------------------------------------------- values
def gather():
    V = {}
    v0, v1 = load_baseline("V0"), load_baseline("V1")
    V["n_sites"], V["n_factors_v0"] = len(v0), len([c for c in v0 if c.startswith("F")])
    V["n_factors_v1"] = len([c for c in v1 if c.startswith("F")])
    v0s = pd.read_csv(W / "v0_distance_summary.csv").set_index("scale")
    rep = v0s.loc["RMS / observed max (paper, V0)"]
    V.update(rep_mean=rep["mean"], rep_median=rep["median"], rep_mode=rep["mode_exact"])
    bs = pd.read_csv(W / "baseline_distance_summary.csv").set_index("scale")
    b2, bo = bs.loc["RMS / 2 (baseline)"], bs.loc["RMS / observed max (paper scale)"]
    V.update(b_mean=b2["mean"], b_median=b2["median"], b_mode=b2["mode_exact"],
             bo_mean=bo["mean"], bo_median=bo["median"], bo_mode=bo["mode_exact"])
    ms = pd.read_csv(W / "baseline_mode_sensitivity.csv")
    m2 = ms[ms.scale == "RMS / 2"]
    V.update(mode_lo=m2["mode"].min(), mode_hi=m2["mode"].max())
    mo = pd.read_csv(T1 / "t1c_mode_sensitivity.csv")
    V["rep_mode_r2"] = float(mo[mo.method == "round to 2 decimals"]["mode"].iloc[0])
    V["rep_mode_b01"] = float(mo[mo.method == "histogram, bin width 0.01"]["mode"].iloc[0])
    Draw = rms_distance(v0, "none")
    i, j = np.unravel_index(np.nanargmax(Draw), Draw.shape)
    V["anchor"] = f"{str(v0.site[i]).strip()} and {str(v0.site[j]).strip()}"
    V["anchor_raw"] = float(np.nanmax(Draw))
    t1d = pd.read_csv(T1 / "t1d_discrepancy_table.csv")
    V["t2_match"] = int((t1d.metric.str.startswith("T2") & (t1d.match == "yes")).sum())
    rc = pd.read_csv(W / "p1_rounding_check.csv")
    t3 = rc[rc.table.str.startswith("Table 3")]
    V["t3_cells"] = len(t3)
    V["t3_ceil"] = int(((t3.published_equals_half_up == False) & t3.denominator.gt(0)).sum())  # noqa: E712
    V["t3_undef"] = int(t3.denominator.eq(0).sum())
    V["n_ties"] = int(rc.exact_tie.sum())
    avg = pd.read_csv(T1 / "t1c_table3_average_row.csv")
    e = avg[avg.cluster == 3].set_index("definition")["value"]
    V["exp_avg_script"] = e["mean of ceil'd script values (all 28)"]
    V["exp_avg_true"] = e["mean of exact rates (defined factors only)"]
    V["f0910_agree"] = int((v0.F09 == v0.F10).sum())
    V["n_partial_2021"] = int((v0.F20 == 2).sum() + (v0.F21 == 2).sum())
    exc = pd.read_csv(config.DATA_DIR / "rule_exceptions.csv")
    V["exc_cells"], V["exc_sites"] = len(exc), exc.site.nunique()
    V["n_rule_partials"] = V["n_partial_2021"] - int((exc.code == 2).sum())
    V["exc_setup_fail_sites"] = ", ".join(sorted(exc[exc.code == 1].site.unique()))
    V["exc_partial_sites"] = ", ".join(sorted(exc[exc.code == 2].site.unique()))
    t3a = pd.read_csv(T1 / "t3a_observed_vs_null.csv").set_index("statistic")
    V.update(h3_raw_obs=t3a.loc["raw_mean", "observed"], h3_raw_null=t3a.loc["raw_mean", "null_mean"],
             h3_raw_rel=t3a.loc["raw_mean", "observed_minus_null_pct"],
             h3_norm_obs=t3a.loc["normalised_mean", "observed"], h3_norm_null=t3a.loc["normalised_mean", "null_mean"],
             h3_max_obs=t3a.loc["max", "observed"], h3_max_null=t3a.loc["max", "null_mean"])
    met = pd.read_csv(W / "sens_metrics.csv").set_index("condition")
    V.update(marg_null=met.loc["S1a", "marg_null_mean"], marg_rel=met.loc["S1a", "marg_rel_diff_pct"])
    pf = pd.read_csv(W / "baseline_per_factor.csv")
    V["pf"] = pf
    hv = pf[pf.agreement <= 0.60].sort_values("agreement")
    V["hv"] = hv
    V.update(n_hv=len(hv), hv_lo=hv.agreement.min(), hv_hi=hv.agreement.max())
    V["hv_binary"] = int((hv.partial == 0).sum())
    sets = pd.read_csv(W / "sens_factor_sets.csv")
    core = sets[sets.set.str.startswith("core")].factor.tolist()
    V["core"], V["core_min"] = core, pf.set_index("factor").loc[core, "agreement"].min()
    top = pf.sort_values("agreement", ascending=False).head(3)
    V["top3"] = ", ".join(f"{fid(r.factor)} ({f3(r.agreement)})" for r in top.itertuples())
    cv = pd.read_csv(W / "sens_cluster_validation.csv")
    V["cv"] = cv

    def row(cond, scope, which):
        return cv[(cv.condition == cond) & (cv.scope == scope) & (cv.which == which)].iloc[0]
    V["a3"], V["asel"] = row("S1a", "all sites", "paper k=3"), row("S1a", "all sites", "data-selected k")
    V["r3"], V["rsel"] = row("S1a", "without LGTM/Tailscale", "paper k=3"), row("S1a", "without LGTM/Tailscale", "data-selected k")
    V["v0k3"] = row("S5-V0", "all sites", "paper k=3")
    coph = pd.read_csv(W / "baseline_cv_cophenetic.csv").set_index("linkage").cophenetic_r
    V["coph"] = coph
    mat = pd.read_csv(W / "sens_matrix.csv", keep_default_na=False)
    det = pd.read_csv(W / "sens_matrix_details.csv", keep_default_na=False).set_index("id")
    V["mat"], V["det"] = mat, det
    P = pd.read_csv(W / "pvalues_holm.csv")
    V.update(n_p=len(P), n_p_raw=int(P["below_0.05_raw"].sum()), n_p_holm=int(P["below_0.05_holm"].sum()),
             min_holm=P.p_holm.min())
    f22 = pd.read_csv(W / "baseline_F22.csv")
    V.update(f22_fail=int(f22.iloc[0].non_match), f22_all=int(f22.iloc[0].pct_half_up),
             f22_app=int(f22.iloc[1].pct_half_up), f22_napp=int(f22.iloc[1].n))
    corr = pd.read_csv(VAR / "hv_factor_correlates.csv").set_index("factor")
    bycat = pd.read_csv(VAR / "hv_rate_by_category.csv").set_index("factor")
    pair = pd.read_csv(VAR / "hv_pairwise_coimplementation.csv")
    stage = pd.read_csv(VAR / "stage_consistency.csv")
    cats = pd.read_csv(VAR / "category_sizes.csv").set_index("category").n_sites
    V.update(corr=corr, bycat=bycat, pair=pair, stage=stage, cats=cats)
    p1326 = pair[((pair.f1 == "F26") & (pair.f2 == "F13")) | ((pair.f1 == "F13") & (pair.f2 == "F26"))].iloc[0]
    V.update(p1326_agree=p1326.pct_agree, p1326_phi=p1326.phi)
    p1627 = pair[((pair.f1 == "F16") & (pair.f2 == "F27")) | ((pair.f1 == "F27") & (pair.f2 == "F16"))].iloc[0]
    V["p1627_phi"] = p1627.phi
    p0403 = pair[((pair.f1 == "F04") & (pair.f2 == "F03")) | ((pair.f1 == "F03") & (pair.f2 == "F04"))].iloc[0]
    V["p0403_phi"] = p0403.phi
    n_tests = len(corr)
    V["n_cat_tests"] = n_tests
    V["f06_holm"] = min(1.0, corr.loc["F06", "p_category_chi2"] * n_tests)
    st = stage.set_index("pair")
    s1427 = st.loc["notify on setup (F14) vs on deletion (F27)"]
    V.update(notify_setup_only=int(s1427["only_F14"]), notify_delete_only=int(s1427["only_F27"]))
    return V


# ------------------------------------------------------------------------------------------- tables
def table_perfactor(pf):
    pf = pf.copy()
    pf["stage"] = pf.factor.map(STAGE)
    pf["o"] = pf.stage.map({s: i for i, s in enumerate(STAGE_ORDER)})
    pf = pf.sort_values(["o", "agreement"], ascending=[True, False])
    rows = []
    for s in STAGE_ORDER:
        d = pf[pf.stage == s]
        rows.append(f"<tr class='grp'><td colspan='7'>{s}</td></tr>")
        for r in d.itertuples():
            cls = " class='hv'" if r.agreement <= 0.60 else ""
            rows.append(f"<tr{cls}><td>{fid(r.factor)} {esc(NAME[r.factor])}</td><td>{r.full}</td><td>{r.partial}</td>"
                        f"<td>{r.non}</td><td>{r.na}</td><td>{f2(r.agreement)}</td><td>{f2(r.entropy)}</td></tr>")
    return ("<table class='t small'><thead><tr><th>Factor</th><th>F</th><th>P</th><th>N</th><th>NA</th>"
            "<th>Agr.</th><th>H</th></tr></thead><tbody>" + "".join(rows) + "</tbody></table>")


def table_matrix(mat):
    sym = {"holds": "&#10003;", "weakens": "&#9680;", "fails": "&#10007;", "n/a": "&ndash;"}
    cols = [c for c in mat.columns if c not in ("id", "conclusion")]
    head = "<tr><th>ID</th><th>Headline conclusion</th>" + "".join(f"<th>{esc(c)}</th>" for c in cols) + "</tr>"
    body = []
    for _, r in mat.iterrows():
        body.append(f"<tr><td>{r['id']}</td><td class='l'>{esc(r['conclusion'])}</td>" +
                    "".join(f"<td>{sym.get(r[c], esc(r[c]))}</td>" for c in cols) + "</tr>")
    return "<table class='t small matrix'><thead>" + head + "</thead><tbody>" + "".join(body) + "</tbody></table>"


def table_cv(cv):
    keep = cv[cv.condition.isin(["S1a", "S1b", "S1c", "S3", "S5-V0", "S5-merge", "S6-V2"])]
    body = []
    for r in keep.itertuples():
        sizes = "/".join(map(str, ast.literal_eval(r.sizes)))
        scope = "all" if r.scope == "all sites" else "w/o 2"
        body.append(f"<tr><td>{r.condition}</td><td>{scope}</td><td>{r.k}</td><td>{sizes}</td><td>{f2(r.silhouette)}</td>"
                    f"<td>{f2(r.min_jaccard)}</td><td>{f2(r.ari_average_complete)}</td><td>{pval(r.p_max_over_k)}</td></tr>")
    return ("<table class='t small'><thead><tr><th>Cond.</th><th>Sites</th><th>k</th><th>Sizes</th><th>Sil.</th>"
            "<th>Min J</th><th>ARI a&ndash;c</th><th>p<sub>max</sub></th></tr></thead><tbody>" + "".join(body) + "</tbody></table>")


SOURCES = [
    ("Required: Create, View, and Manage Passkeys in Account Settings (2023)", "F01, F02, F08, F23, F24"),
    ("Required: Sign In with a Passkey (2023)", "F17, F18, F19"),
    ("Optional: New Account Creation (2023); Deprecate SMS OTP; Account Recovery", "F06; F07; F11"),
    ("Optional: Cross-Device Sign-In (2024)", "F10, F20"),
    ("Optional: Management UI for all passkey types (2024)", "F12"),
    ("Optional: Remove Passkeys from Account Settings (2024)", "F25, F27, F28"),
    ("Optional: Passkeys across websites and apps (2024)", "F22"),
    ("Security-key patterns (2022, written for second-factor keys)", "F03, F09, F21"),
    ("Authors' open and axial coding (no guideline)", "F04, F05, F13, F15, F26"),
    ("No derivation given in the codebook", "F14, F16"),
]


def table_sources():
    return ("<table class='t small'><thead><tr><th>FIDO pattern (label, year)</th><th>Factors</th></tr></thead><tbody>" +
            "".join(f"<tr><td class='l'>{esc(a)}</td><td>{esc(b)}</td></tr>" for a, b in SOURCES) + "</tbody></table>")


CAUSES = [
    ("F04", "Learn-more link (FIDO) vs inline text (Google); content upkeep", "top-1000 vs rest"),
    ("F16", "No source; renames are label changes, not security events", "co-occurs with F27"),
    ("F15", "Silent for synced passkeys; site labels never reach the password manager", "&ndash;"),
    ("F03", "2022 pattern predates passkeys; desktop second-factor framing", "sector"),
    ("F18", "Conditional WebAuthn request plus server work; uneven browser support", "sector (small n)"),
    ("F22", "Asset links, app release, associated domains, team coordination", "&ndash;"),
    ("F02", "FIDO: above passwords; Google: same level", "&ndash;"),
    ("F26/F13", "No guideline; site risk policy and session design", "one policy (agree)"),
    ("F27", "On-screen message vs out-of-band notice undefined", "setup-only notices"),
    ("F06", "Phased rollout puts sign-up last; funnel and onboarding risk", "sector"),
]


def table_causes(V):
    corr, bycat = V["corr"], V["bycat"]
    ev = {
        "F04": f"{pct(corr.loc['F04', 'pct_top1000'])} vs {pct(corr.loc['F04', 'pct_rank_gt_1000'])} (p = {pval(corr.loc['F04', 'p_rank_fisher'])})",
        "F16": f"&phi; = {f2(V['p1627_phi'])} with F27",
        "F15": f"IT {pct(bycat.loc['F15', 'Information Technology'])} vs e-commerce {pct(bycat.loc['F15', 'E-Commerce'])} (n.s.)",
        "F03": f"finance {pct(bycat.loc['F03', 'Finance'])} vs e-commerce {pct(bycat.loc['F03', 'E-Commerce'])} (p = {pval(corr.loc['F03', 'p_category_chi2'])})",
        "F18": f"lifestyle {pct(bycat.loc['F18', 'Lifestyle & Leisure'])} (n = {V['cats']['Lifestyle & Leisure']}) (p = {pval(corr.loc['F18', 'p_category_chi2'])})",
        "F22": f"{V['f22_app']}% of {V['f22_napp']} app sites fail",
        "F02": "no clear pattern",
        "F26/F13": f"agree on {pct(V['p1326_agree'])} of sites, &phi; = {f2(V['p1326_phi'])}",
        "F27": f"{V['notify_setup_only']} notify on setup only, {V['notify_delete_only']} on deletion only",
        "F06": f"identity providers {pct(bycat.loc['F06', 'Authentication Provider'])} vs finance {pct(bycat.loc['F06', 'Finance'])} (Holm p = {V['f06_holm']:.3f})",
    }
    body = "".join(f"<tr><td>{f}</td><td class='l'>{c}</td><td class='l'>{ev[f]}</td></tr>" for f, c, _ in CAUSES)
    return ("<table class='t small'><thead><tr><th>Factor</th><th>Likely reasons (from sources)</th>"
            "<th>Exploratory check in the data</th></tr></thead><tbody>" + body + "</tbody></table>")


# ------------------------------------------------------------------------------------------- document
CSS = """
@page { size: Letter; margin: 0.75in 0.62in 0.9in 0.62in; }
* { box-sizing: border-box; }
body { font-family: 'Times New Roman', Times, serif; font-size: 9.6pt; line-height: 1.17; color: #000; margin: 0; }
.head { text-align: center; margin-bottom: 10pt; }
.head h1 { font-size: 21pt; font-weight: normal; line-height: 1.12; margin: 0 0 9pt 0; }
.authors { font-size: 10.5pt; margin-bottom: 2pt; }
.affil { font-size: 9pt; font-style: italic; line-height: 1.2; }
.authorrow { display: flex; justify-content: center; gap: 0.45in; margin-top: 2pt; }
.author { text-align: center; }
.aname { font-size: 10.5pt; margin-bottom: 2pt; }
.cols { column-count: 2; column-gap: 0.24in; text-align: justify; hyphens: auto; -webkit-hyphens: auto; }
p { margin: 0 0 0 0; text-indent: 1em; }
p.noind, h2 + p, h3 + p, .abstract p { text-indent: 0; }
.abstract { font-weight: bold; font-size: 8.8pt; line-height: 1.16; margin-bottom: 6pt; }
.abstract i { font-weight: bold; }
.keywords { font-size: 8.8pt; font-weight: bold; margin-bottom: 8pt; }
h2 { font-size: 9.6pt; font-weight: normal; font-variant: small-caps; letter-spacing: 0.03em; text-align: center; margin: 10pt 0 4pt 0; break-after: avoid; }
h3 { font-size: 9.6pt; font-weight: normal; font-style: italic; margin: 6pt 0 2pt 0; break-after: avoid; }
ul, ol { margin: 2pt 0 2pt 1.2em; padding: 0; }
li { margin: 0 0 1.5pt 0; }
figure { margin: 6pt 0 8pt 0; break-inside: avoid; text-align: center; }
figure img { width: 100%; }
figure.span, div.span { column-span: all; }
figcaption, .tcap { font-size: 8pt; text-align: justify; line-height: 1.15; }
figcaption b, .tcap b { font-weight: normal; }
.tcap { text-align: center; font-variant: small-caps; margin: 6pt 0 2pt 0; }
.tcap .sub { display: block; font-variant: normal; font-size: 8pt; }
table.t { border-collapse: collapse; width: 100%; margin: 0 0 8pt 0; break-inside: avoid; }
table.t th, table.t td { border-bottom: 0.4pt solid #bbb; padding: 1.2pt 3pt; text-align: center; vertical-align: top; }
table.t thead th { border-top: 0.9pt solid #000; border-bottom: 0.6pt solid #000; font-weight: bold; }
table.t tbody tr:last-child td { border-bottom: 0.9pt solid #000; }
table.small { font-size: 7.4pt; line-height: 1.12; }
table.t td:first-child { text-align: left; }
table.t td.l, table.t th.l { text-align: left; }
tr.grp td { font-style: italic; background: #f0f0f0; text-align: left; }
tr.hv td { font-weight: bold; }
table.matrix td { padding: 1pt 2pt; }
.refs { font-size: 7.8pt; line-height: 1.15; text-align: left; hyphens: none; }
.refs p { word-break: break-word; }
.refs p { text-indent: -1.6em; padding-left: 1.6em; margin-bottom: 2pt; }
code { font-family: 'Consolas', monospace; font-size: 8pt; }
.wrap { break-inside: avoid; }
"""


def build_html(V):
    a3, asel, r3, rsel, v0k3 = V["a3"], V["asel"], V["r3"], V["rsel"], V["v0k3"]
    det, coph = V["det"], V["coph"]
    sz = lambda r: "/".join(map(str, ast.literal_eval(r["sizes"])))  # noqa: E731
    jac = lambda c: re.findall(r"[0-9.]+$", det.loc['C7', c])[0]  # noqa: E731
    cvt = V["cv"]
    row = lambda c, sc, w: cvt[(cvt.condition == c) & (cvt.scope == sc) & (cvt.which == w)].iloc[0]  # noqa: E731
    hv_list = ", ".join(f"{fid(r.factor)} {NAME[r.factor]}" for r in V["hv"].itertuples())
    pv_dist = PV.DISTANCE
    body = f"""
<div class='head'>
<h1>Passkeys in the Wild, Revisited: Reproducing, Correcting, and Explaining Variation in Passkey User Experience Across 111 Websites</h1>
<div class='authorrow'>
<div class='author'><div class='aname'>Dev Singh Shekhawat</div><div class='affil'>Roll No. 2310110099<br>Department of CSE<br>Shiv Nadar University</div></div>
<div class='author'><div class='aname'>Neeraj Yadav</div><div class='affil'>Roll No. 2310110199<br>Department of CSE<br>Shiv Nadar University</div></div>
<div class='author'><div class='aname'>Arnav Goel</div><div class='affil'>Roll No. 2310110069<br>Department of CSE<br>Shiv Nadar University</div></div>
</div>
</div>
<div class='cols'>
<div class='abstract'><p><i>Abstract</i>&mdash;Ramat et al. (SOUPS 2026) coded {V['n_sites']} passkey-enabled websites on {V['n_factors_v0']} comparison factors derived from the FIDO Alliance design guidelines and reported moderate cross-site consistency and three clusters of implementations. We reproduce their analysis from the released data and code, correct it where their own data shows a defect, and ask why websites differ. The reproduction is exact: the distance matrix is bit-identical, the three-cluster partition and all {V['t2_match']} overall implementation rates are recovered. Two factor pairs encode the same information: F09 and F10 are identical on {V['f0910_agree']}/{V['n_sites']} sites, and by the stated coding rule the partial level of F20/F21 repeats them. Removing this duplication dissolves the paper's middle cluster. The mean pairwise distance stays within {abs(V['marg_rel']):.1f}% of what the factors' marginal distributions predict, so it mainly summarizes prevalence. No cluster solution beyond two outlier sites passes standard validation, and no permutation result survives a family-wise correction. Websites differ most on {V['n_hv']} of {V['n_factors_v1']} factors. Tracing each to its source shows that the guidance for these factors is missing, optional, dated, or inconsistent across sources, and that two carry real engineering cost. We propose eight changes to the FIDO guidelines, chief among them testable acceptance criteria, and four changes to the factor framework.</p></div>
<div class='keywords'><i>Index Terms</i>&mdash;passkeys, FIDO2, WebAuthn, usable security, reproducibility, design guidelines, cluster validation</div>

<h2>I. Introduction</h2>
<p class='noind'>Passkeys replace passwords with public-key credentials held by a platform authenticator, a password manager, or a security key. Because each website integrates them on its own, users meet different flows from site to site. Ramat et al. [1] measured this variation. They coded {V['n_sites']} websites listed on passkeys.directory against {V['n_factors_v0']} factors derived from the FIDO Alliance design guidelines [3] and from their own open coding. They summarized cross-site consistency with an adjusted Euclidean distance and grouped the sites into three clusters, which they called Standard (89 sites), Selective (20) and Experimental (2). They reported mean, median and mode pairwise distances of {pv_dist['mean']:.2f}, {pv_dist['median']:.2f} and {pv_dist['mode']:.2f}, interpreted as moderate consistency.</p>
<p>The authors released their coded data and analysis scripts [2]. This paper uses that release to answer three questions. First, does the analysis reproduce, and does it hold under scrutiny? Second, on which factors do websites differ most? Third, why do they differ, and what would make the source guidance produce more consistent implementations?</p>
<p>Our contributions are:</p>
<ul>
<li>An exact reproduction of the original analysis, and an account of every discrepancy between the paper, its scripts and its data (Section III).</li>
<li>A minimal-deviation baseline that removes two duplicated factor encodings and an anchor-dependent normalization while keeping the authors' method otherwise, with cluster validation and seven sensitivity analyses (Sections IV&ndash;VI).</li>
<li>A per-factor consistency analysis identifying the {V['n_hv']} factors on which websites split, a trace of all {V['n_factors_v0']} factors to their sources, and an investigation of likely reasons for the variation (Sections V and VII).</li>
<li>Eight recommendations for the FIDO design guidelines and four for factor-based passkey audits (Section VIII).</li>
</ul>

<h2>II. Background</h2>
<h3>A. Passkeys and the design guidelines</h3>
<p class='noind'>Passkeys build on the W3C Web Authentication API [7]. A site registers a credential through <code>navigator.credentials.create()</code> and can restrict which authenticators qualify, for example with <code>authenticatorAttachment</code>. It signs users in through <code>navigator.credentials.get()</code>, optionally inside the browser's autofill (conditional mediation) [8]. The FIDO Alliance publishes design guidelines for consumer passkeys on Passkey Central [3]. They are organized as patterns labelled Required, Optional or Security-key, each with flows, sample copy and research notes. Google [4] and Microsoft [5] publish their own guidance. NIST SP 800-63B-4 [6] sets normative rules for authenticator management, including notifications when an authenticator is bound.</p>
<h3>B. The original study</h3>
<p class='noind'>Ramat et al. [1] derived 23 factors deductively from the FIDO patterns and five more from open and axial coding of recorded journeys. Two researchers coded each site as not applicable (0), non-match (1), partial match (2) or full match (3), resolving disagreements by discussion, on Windows 11 with Chrome. The distance between two sites is the root-mean-square (RMS) code difference over the factors applicable to both, divided by the largest distance in the sample. Clustering used average linkage with three clusters.</p>
<h3>C. Methods we rely on</h3>
<p class='noind'>We assess clusters with the silhouette width [12], cophenetic correlation [17], the adjusted Rand index (ARI) [16] and bootstrap Jaccard stability [13]. Following common practice, an average silhouette below 0.25 is treated as no substantial structure [18]. Multiple tests are corrected with Holm's method [14]. Gower's coefficient [15] serves as an alternative distance.</p>

<h2>III. Data and Reproduction</h2>
<p class='noind'>We downloaded the twelve files of the Zenodo record [2] (CC BY 4.0) through the Zenodo API and verified each MD5 against the record. The coded data cover {V['n_sites']} sites and {V['n_factors_v0']} factors, with no blanks and every value in {{0,1,2,3}}. We ran the authors' three scripts unchanged in an environment built only from their requirements file. One script imports a module that is neither listed nor used; with a two-line stub for that import, all scripts ran and regenerated the published workbooks byte for byte.</p>
<p>We then re-implemented the pipeline from the paper's description. The independent distance matrix is bit-identical to the authors'. Average linkage reproduces the 89/20/2 partition with identical membership. All {V['t2_match']} overall implementation rates (Table 2 of [1]) match, and the summary statistics are {f2(V['rep_mean'])}, {f2(V['rep_median'])} and {f2(V['rep_mode'])} (mean, median, mode). Three reporting issues remain. First, the per-cluster script rounds up with a ceiling function, so {V['t3_ceil']} of the {V['t3_cells']} Table 3 cells are one point higher than conventional rounding (e.g., 44/89 = 49.4% printed as 50%). Second, {V['t3_undef']} cells in which every site of a cluster is not applicable are printed as 0% rather than undefined. The Experimental average of {PV.TABLE3_AVERAGE[2]} counts them as zeros; the mean over defined factors is {V['exp_avg_true']:.1f}. Third, the mode is the most frequent exact distance. Rounding to two decimals gives {f2(V['rep_mode_r2'])} instead, and a 0.01-wide histogram gives {V['rep_mode_b01']:.3f}. The 0&ndash;1 scale is set by a single pair of sites, {V['anchor']}, whose raw RMS distance of {V['anchor_raw']:.3f} becomes 1.</p>

<h2>IV. A Minimal-Deviation Baseline</h2>
<p class='noind'>Our baseline keeps the authors' method except where their data shows a defect or a value is a reporting artefact. Fig. 1 shows the evidence for the two factor-set changes.</p>
<figure class='span'><img src='{img(A / "figure_B4_dependency_crosstabs.png")}'><figcaption>Fig. 1. Cross-tabulations of the original codes (111 sites). (a) F09 HSK-Setup and F10 Cross-Device-Setup are identical. (b, c) Partial codes on F20 and F21 almost always coincide with a non-match on F10 or F09, as the paper's coding rule prescribes.</figcaption></figure>
<p><b>D1 (merge).</b> F09 and F10 are identical on {V['f0910_agree']} of {V['n_sites']} sites, so the same information was counted twice. We merge them into one factor, roaming-authenticator enrollment. The pattern is consistent with one WebAuthn configuration choice (unverified): restricting registration to platform authenticators excludes both security keys and phone-based registration [7].</p>
<p><b>D2 (recode).</b> The paper codes F20 Cross-Device-Usage and F21 HSK-Usage as partial when F10 or F09 fails. {V['n_rule_partials']} of the {V['n_partial_2021']} partial cells follow that rule, so the partial level repeats the setup factor. We recode both as accepted at login (partial or full &rarr; 3; non-match &rarr; 1). {V['exc_cells']} cells in {V['exc_sites']} sites depart from the stated coding rule. Four sites ({V['exc_setup_fail_sites']}) fail setup but are coded non-match rather than partial. In {V['exc_partial_sites']}, partials appear although setup is supported. We keep these cells as coded and test them in sensitivity analysis S1.</p>
<p><b>D3 (scale).</b> We divide the RMS distance by its theoretical maximum of 2 instead of the observed maximum. Both are constant scalings, so linkage and partitions are unchanged (verified by regression test), but values no longer depend on the sample's most extreme pair.</p>
<p><b>D4&ndash;D5 (reporting).</b> Rates are rounded half-up on the exact rational value. No exact .5 ties occur ({V['n_ties']} in all reported cells), so half-up and half-even agree. Undefined rates are shown as a dash. We also report full, partial, non-match and not-applicable counts separately, and the F22 failure rate over both denominators.</p>
<p>All other codes, including every not-applicable cell, are unchanged. The resulting baseline (V1) has {V['n_factors_v1']} factors. It is frozen with checksums and guarded by 21 regression tests.</p>

<h2>V. Where Websites Differ</h2>
<p class='noind'>On the absolute scale, the baseline's mean, median and modal pairwise distances are {f3(V['b_mean'])}, {f3(V['b_median'])} and {f3(V['b_mode'])}; on the paper's scale they are {f3(V['bo_mean'])}, {f3(V['bo_median'])} and {f3(V['bo_mode'])}. Across exact values, rounding and bin widths of 0.005&ndash;0.1, the mode ranges from {f3(V['mode_lo'])} to {f3(V['mode_hi'])}. More importantly, the mean barely depends on how sites resemble each other. We shuffled each factor column independently across sites, which keeps every factor's distribution and destroys any joint structure. The shuffled data give a mean of {f3(V['marg_null'])}, within {abs(V['marg_rel']):.2f}% of the observed value. In the original data the un-normalized mean differs from its null by {V['h3_raw_rel']:.2f}%. The paper-scale mean differs more ({f3(V['h3_norm_obs'])} vs {f3(V['h3_norm_null'])}), but only because the observed maximum is larger than in shuffled data ({f3(V['h3_max_obs'])} vs {f3(V['h3_max_null'])}). A single distance summary therefore restates implementation rates. We report per-factor consistency instead: the share of applicable site pairs with identical codes (agreement), and the entropy of the codes normalized to [0,1].</p>
<figure><img src='{img(A / "figure_B1_per_factor_agreement.png")}'><figcaption>Fig. 2. Per-factor agreement in the baseline, grouped by journey stage. An even split of a yes/no factor gives 0.50.</figcaption></figure>
<p>Fig. 2 and Table I show the result. Agreement is highest for {V['top3']}. All {len(V['core'])} factors with at least 90% full matches show high current agreement (minimum {f2(V['core_min'])}). In contrast, {V['n_hv']} factors have agreement between {f2(V['hv_lo'])} and {f2(V['hv_hi'])}: {hv_list}. {V['hv_binary']} of them use no partial code, so for them low agreement means that roughly half of the sites implement the feature and half do not. For F22, {V['f22_fail']} sites fail: {V['f22_all']}% of all sites, the paper's figure, but {V['f22_app']}% of the {V['f22_napp']} sites that have an app.</p>
<div class='wrap'><div class='tcap'>Table I<span class='sub'>Per-factor consistency in the baseline (F/P/N/NA = full, partial, non-match, not applicable; Agr. = agreement; H = normalized entropy). Bold: agreement &le; 0.60.</span></div>
{table_perfactor(V['pf'])}</div>

<h2>VI. Cluster Structure and Sensitivity</h2>
<p class='noind'>Applying the authors' procedure to the baseline gives three clusters of {sz(a3)} sites (original factors: {'/'.join(map(str, PV.CLUSTER_SIZES))}), with silhouette {f3(a3['silhouette'])}. The silhouette peaks at k = {int(asel['k'])} ({f3(asel['silhouette'])}, sizes {sz(asel)}), which only separates LGTM and Tailscale; the largest merge-height gap is also at k = {int(asel['selected_k_gap'])} (Fig. 3). Average linkage has cophenetic correlation {f3(coph['average'])}. At k = 3, average linkage agrees with complete linkage at ARI {f3(a3['ari_average_complete'])} and with Ward at {f3(a3['ari_average_ward'])}. With the two outliers removed, the best solution has k = {int(rsel['k'])} (sizes {sz(rsel)}, silhouette {f3(rsel['silhouette'])}, ARI with complete linkage {f3(rsel['ari_average_complete'])}). Against criteria fixed in advance (silhouette &ge; 0.25, bootstrap Jaccard &ge; 0.75, permutation p &lt; 0.05, ARI &ge; 0.8, no cluster below six sites), no solution among the remaining sites is robust.</p>
<figure class='span'><img src='{img(A / "figure_B3_dendrogram_k_selection.png")}'><figcaption>Fig. 3. (a) Average-linkage dendrogram of the baseline. (b) Silhouette by k for all sites and without LGTM and Tailscale; bands show the 5&ndash;95% range of a 500-permutation column-shuffle null. (c) Range of cut heights giving exactly k clusters.</figcaption></figure>
<p>Table II and Table III test ten headline conclusions under seven conditions. S1 varies the {V['exc_cells']} rule-exception cells: (a) as coded, (b) recoded to follow the rule, (c) those sites excluded. S2 excludes the outliers. S3 uses Gower distance. S4 merges partial codes into full or into non-match. S5 compares the original factors, the merge alone, and the baseline. S6 codes structural not-applicable cells as non-match. S7 applies a Holm correction to all {V['n_p']} permutation p-values from both phases.</p>
<p>Four conclusions hold in every condition: F09 and F10 are identical (C1); the mean distance tracks its marginal expectation (C2); LGTM and Tailscale are outliers (C4); and the mean distance is stable (C10). The paper's Selective cluster reappears only with the original factors (best Jaccard {jac('S5-V0')}). Merging F09 and F10 alone removes it ({jac('S5-merge')}; baseline {jac('S1a')}). In the baseline, a split of four sites (C6) passes validation among the remaining sites (p = {pval(rsel['p_max_over_k'])}). It disappears when the rule-exception cells follow the stated rule (permutation p = {pval(row('S1b','without LGTM/Tailscale','data-selected k')['p_max_over_k'])}) and when those sites are excluded, and it does not survive the Holm correction. Its members are exactly the four sites whose cells depart from the rule, so we do not treat them as a group. Of the {V['n_p']} permutation p-values, {V['n_p_raw']} are below 0.05 before correction and {V['n_p_holm']} after. With 500 permutations the smallest attainable p is 1/501, so the smallest Holm-adjusted value is {f3(V['min_holm'])}. S7 therefore shows that none of these results survives a family-wise correction at this resolution, not that the effects are absent.</p>
<div class='span wrap'><div class='tcap'>Table II<span class='sub'>Sensitivity matrix (&#10003; holds, &#9680; weakens, &#10007; fails, &ndash; not applicable). Criteria were fixed before the runs.</span></div>
{table_matrix(V['mat'])}</div>
<div class='wrap'><div class='tcap'>Table III<span class='sub'>Cluster validation, average linkage (w/o 2 = without LGTM and Tailscale; Min J = smallest bootstrap Jaccard; p<sub>max</sub> = permutation p, silhouette maximized over k = 2&ndash;10).</span></div>
{table_cv(V['cv'])}</div>

<h2>VII. Why Factors Vary</h2>
<h3>A. Where the factors come from</h3>
<p class='noind'>The paper's codebook maps 21 factors to named FIDO patterns, five to the authors' own coding, and none to F14 Setup-Notification and F16 Update-Notification (Table IV). We read every pattern page on Passkey Central and the related Google, Microsoft and NIST guidance, along with the platform documentation each factor depends on [3]&ndash;[11]. The guidelines are descriptive: none of the pattern pages gives pass/fail acceptance criteria, and requirement language is rare. The security-key patterns were written in 2022 for keys used as a second factor on desktop sites, before passkeys.</p>
<div class='wrap'><div class='tcap'>Table IV<span class='sub'>Sources of the 28 factors</span></div>
{table_sources()}</div>
<h3>B. Likely reasons, factor by factor</h3>
<p class='noind'>Table V summarizes the likely reasons for each high-variation factor and an exploratory check in the authors' data. The checks relate implementation to site category, to rank (top-1,000 or not) and to the other factors. They involve {V['n_cat_tests']} tests per family, small groups and uncorrected p-values, and serve only to see whether the data are compatible with a reason.</p>
<div class='span wrap'><div class='tcap'>Table V<span class='sub'>High-variation factors: likely reasons and exploratory evidence</span></div>
{table_causes(V)}</div>
<p>Six reasons recur. <i>No guidance:</i> re-authentication (F13, F26) and update notices (F16) have no FIDO pattern, and FIDO explicitly leaves identity verification to each site. F13 and F26 agree on {pct(V['p1326_agree'])} of sites, so they measure one site-wide policy. <i>Optional or staged guidance:</i> FIDO and Microsoft both recommend starting with passkey creation in account settings and adding sign-up and app support later (F06, F22). <i>Conflicting guidance:</i> FIDO asks for the passkey interface above passwords, while Google asks for parity at the same heading level (F02). Education is a link in one place and inline text in another (F04). A deletion notice is an on-screen message in one pattern and an email template in another (F27). <i>Engineering cost:</i> autofill needs a pending conditional WebAuthn request and server changes [8], and one passkey across website and app needs asset-link files, a new app release and coordination between teams [10], [11]. <i>Site policy and sector:</i> passkey sign-up is common among identity providers ({pct(V['bycat'].loc['F06', 'Authentication Provider'])}) and rare in finance ({pct(V['bycat'].loc['F06', 'Finance'])}), the only sector difference that survives correction. <i>Dated guidance:</i> the 2022 security-key patterns explain why awareness of security keys is uneven (F03). Part of the measured variation comes from the factor definitions themselves: partial codes on F13 and F26 depend on session age, and F27 does not say whether an on-screen message counts.</p>

<h2>VIII. Recommendations</h2>
<h3>A. For the FIDO design guidelines</h3>
<ol>
<li><b>Testable criteria.</b> State each recommendation as MUST, SHOULD or MAY, with an observable check. Version the pattern set and keep a change log.</li>
<li><b>Passkey-era security-key guidance.</b> Merge the 2022 patterns into the 2024 management pattern. Explain that platform-only registration blocks security keys and cross-device registration, and point to WebAuthn hints [7].</li>
<li><b>An account-security-events pattern.</b> Specify re-authentication before adding or removing a passkey and which events trigger out-of-band notices, aligned with NIST, which requires a notice when an authenticator is added [6].</li>
<li><b>A specified passkey card.</b> Define a default label (provider name from the AAGUID, creation and last-use dates) and whether renaming synced passkeys is recommended.</li>
<li><b>Signal API instead of manual cleanup.</b> Replace the manual step of telling users to delete removed passkeys from their password manager with the WebAuthn Signal API where supported [9].</li>
<li><b>Resolved conflicts.</b> Agree with Google and Microsoft on priority versus parity, on how education is shown, and on what counts as a notification.</li>
<li><b>Implementation checklists.</b> Link the autofill and app-and-web patterns to concrete technical steps and a dated browser and platform support table [8], [10], [11].</li>
<li><b>Named rollout levels.</b> Turn the recommended phasing (settings, then sign-up, then apps) into named levels, so sites can state their stage and differences between stages are not read as inconsistency.</li>
</ol>
<h3>B. For factor-based audits</h3>
<ul>
<li>Code each behavior on its own and record why a cell is not applicable; never derive one factor's code from another.</li>
<li>Document a source for every factor; F14 and F16 currently have none.</li>
<li>Split deletion notices into on-screen confirmation and out-of-band notice, and record session age.</li>
<li>Report re-authentication at setup and at deletion as one policy, or together.</li>
</ul>

<h2>IX. Limitations</h2>
<p class='noind'>We used only the released data and code. We visited no website and contacted no developer, so the reasons in Section VII are inferences from public guidance and correlations, not established causes. A developer survey or interviews would be needed to confirm them. The recommendations have not been evaluated with FIDO or with websites. The data reflect one snapshot on Windows 11 and Chrome, cannot separate site from browser behavior, include no inter-rater statistics, and come from a self-selected directory of sites. The sector analysis rests on small groups. Permutation tests at 500 permutations cannot pass a family-wise correction across {V['n_p']} tests.</p>

<h2>X. Conclusion</h2>
<p class='noind'>The original analysis reproduces exactly, and its data support some of its conclusions: core passkey features show high current agreement, while supporting features remain uneven. Two of its central quantities do not hold up. The three clusters depend on one duplicated configuration and do not pass validation, and the distance summaries restate prevalence. The factors on which websites differ are, almost without exception, those for which the source guidance is missing, optional, dated or inconsistent. Making the FIDO guidelines testable and complete is therefore the most direct way to make passkey experiences more consistent, and to make them measurable over time.</p>

<h2>Data and Code Availability</h2>
<p class='noind'>The original data and code are available from [2]. Our pipeline, the frozen baseline, regression tests and all generated tables are in the project repository. A single entry point regenerates every number in this paper.</p>

<h2>References</h2>
<div class='refs'>
<p>[1] Ramat, Kartchner, Clark, and Seamons, &ldquo;Passkeys in the wild: A systematic study of FIDO2 user experience consistency across websites,&rdquo; in <i>Proc. Twenty-Second Symp. Usable Privacy and Security (SOUPS)</i>, USENIX, 2026.</p>
<p>[2] Ramat et al., &ldquo;Passkeys in the wild: Data and analysis scripts,&rdquo; Zenodo, 2026, doi: {config.ZENODO_DOI}. CC BY 4.0.</p>
<p>[3] FIDO Alliance, &ldquo;Design guidelines (Passkey Central),&rdquo; https://www.passkeycentral.org/design-guidelines/, accessed Nov. 2026.</p>
<p>[4] Google, &ldquo;Passkeys user interface design&rdquo; and &ldquo;Communicating passkeys,&rdquo; https://developers.google.com/identity/passkeys/ux/, accessed Nov. 2026.</p>
<p>[5] Microsoft, &ldquo;Design guidelines for passkeys,&rdquo; https://learn.microsoft.com/en-us/windows/apps/develop/security/design, accessed Nov. 2026.</p>
<p>[6] D. Temoshok et al., &ldquo;Digital identity guidelines: Authentication and authenticator management,&rdquo; NIST SP 800-63B-4, 2025.</p>
<p>[7] W3C, &ldquo;Web Authentication: An API for accessing public key credentials, Level 3,&rdquo; https://www.w3.org/TR/webauthn-3/.</p>
<p>[8] web.dev, &ldquo;Sign in with a passkey through form autofill,&rdquo; https://web.dev/articles/passkey-form-autofill.</p>
<p>[9] Chrome for Developers, &ldquo;Keep passkeys consistent with credentials on your server with the Signal API,&rdquo; https://developer.chrome.com/docs/identity/webauthn-signal-api, 2024.</p>
<p>[10] passkeys.dev, &ldquo;Related origin requests,&rdquo; https://passkeys.dev/docs/advanced/related-origins/.</p>
<p>[11] Google, &ldquo;Set up credential sharing between your app and website,&rdquo; https://developers.google.com/identity/credential-sharing/set-up.</p>
<p>[12] P. J. Rousseeuw, &ldquo;Silhouettes: A graphical aid to the interpretation and validation of cluster analysis,&rdquo; <i>J. Comput. Appl. Math.</i>, vol. 20, pp. 53&ndash;65, 1987.</p>
<p>[13] C. Hennig, &ldquo;Cluster-wise assessment of cluster stability,&rdquo; <i>Comput. Stat. Data Anal.</i>, vol. 52, no. 1, pp. 258&ndash;271, 2007.</p>
<p>[14] S. Holm, &ldquo;A simple sequentially rejective multiple test procedure,&rdquo; <i>Scand. J. Stat.</i>, vol. 6, no. 2, pp. 65&ndash;70, 1979.</p>
<p>[15] J. C. Gower, &ldquo;A general coefficient of similarity and some of its properties,&rdquo; <i>Biometrics</i>, vol. 27, no. 4, pp. 857&ndash;871, 1971.</p>
<p>[16] L. Hubert and P. Arabie, &ldquo;Comparing partitions,&rdquo; <i>J. Classification</i>, vol. 2, pp. 193&ndash;218, 1985.</p>
<p>[17] R. R. Sokal and F. J. Rohlf, &ldquo;The comparison of dendrograms by objective methods,&rdquo; <i>Taxon</i>, vol. 11, no. 2, pp. 33&ndash;40, 1962.</p>
<p>[18] L. Kaufman and P. J. Rousseeuw, <i>Finding Groups in Data: An Introduction to Cluster Analysis</i>. New York: Wiley, 1990.</p>
</div>
</div>
"""
    return f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>Passkeys in the Wild, Revisited</title><style>{CSS}</style></head><body>{body}</body></html>"


def to_pdf(html_path: Path, pdf_path: Path):
    edge = next((p for p in EDGE if p.exists()), None) or shutil.which("msedge")
    if not edge:
        print("  Microsoft Edge not found; paper.html written, PDF skipped")
        return False
    subprocess.run([str(edge), "--headless", "--disable-gpu", "--no-pdf-header-footer",
                    f"--print-to-pdf={pdf_path}", html_path.resolve().as_uri()], check=True, timeout=180,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return pdf_path.exists()


def main():
    OUT.mkdir(exist_ok=True)
    V = gather()
    h = build_html(V)
    (OUT / "paper.html").write_text(h, encoding="utf-8")
    ok = to_pdf(OUT / "paper.html", OUT / "paper.pdf")
    print(f"paper_build done (pdf={'yes' if ok else 'no'})")


if __name__ == "__main__":
    main()
