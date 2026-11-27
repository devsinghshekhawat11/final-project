"""Phase 2 / P5: paper-ready tables (CSV + LaTeX booktabs) and figures (PDF + 300-dpi PNG), plus the
deviation register (baseline/DEVIATIONS.md and Table B6). Reads only baseline/work/ and tables/."""
from __future__ import annotations

import ast

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from scipy.cluster.hierarchy import dendrogram

from baseline import config
from baseline import paper_values as PV
from baseline.data import load_baseline
from baseline.factors import NAME, PATTERN, STAGE, STAGE_ORDER, label

W, A = config.WORK_DIR, config.ASSETS_DIR
T1 = config.PROJECT_ROOT / "tables"
OKABE = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#000000"]
STAGE_COLOR = dict(zip(STAGE_ORDER, OKABE[:4]))
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7, "xtick.labelsize": 6,
                     "ytick.labelsize": 6, "legend.fontsize": 6, "font.family": "DejaVu Sans",
                     "pdf.fonttype": 42, "svg.hashsalt": "baseline", "axes.spines.top": False,
                     "axes.spines.right": False})
SINGLE, FULL = 3.3, 7.0


# ------------------------------------------------------------------------------ export helpers
def tex_escape(s) -> str:
    s = str(s)
    for a, b in (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("$", r"\$"), ("#", r"\#"),
                 ("_", r"\_"), ("{", r"\{"), ("}", r"\}"), ("~", r"\textasciitilde{}"), ("^", r"\^{}"),
                 ("≤", r"$\le$"), ("≥", r"$\ge$"), ("→", r"$\rightarrow$"), ("–", "--"), ("Δ", r"$\Delta$")):
        s = s.replace(a, b)
    return s


def to_booktabs(df: pd.DataFrame, caption: str, label_: str, colfmt=None) -> str:
    cols = list(df.columns)
    colfmt = colfmt or "l" * len(cols)
    L = [r"\begin{table*}[t]" if len(cols) > 6 else r"\begin{table}[t]", r"\centering", r"\small",
         rf"\caption{{{tex_escape(caption)}}}", rf"\label{{{label_}}}", rf"\begin{{tabular}}{{{colfmt}}}", r"\toprule",
         " & ".join(tex_escape(c) for c in cols) + r" \\", r"\midrule"]
    for _, r in df.iterrows():
        L.append(" & ".join(tex_escape(v) for v in r.values) + r" \\")
    L += [r"\bottomrule", r"\end{tabular}", r"\end{table*}" if len(cols) > 6 else r"\end{table}"]
    return "\n".join(L) + "\n"


def save_table(df: pd.DataFrame, stem: str, caption: str, colfmt=None):
    df.to_csv(A / f"{stem}.csv", index=False, encoding="utf-8-sig")  # BOM so Excel reads UTF-8
    (A / f"{stem}.tex").write_text(to_booktabs(df, caption, f"tab:{stem}", colfmt), encoding="utf-8")


def save_fig(fig, stem: str):
    fig.savefig(A / f"{stem}.pdf", bbox_inches="tight", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(A / f"{stem}.png", dpi=300, bbox_inches="tight", metadata={"Software": None})
    plt.close(fig)


def f3(x):
    return "–" if pd.isna(x) else f"{x:.3f}"


def fpct(x):
    return "–" if pd.isna(x) else f"{int(x)}"


# ------------------------------------------------------------------------------ tables
def table_b1(pf):
    pf = pf.copy()
    pf["stage"] = pf.factor.map(STAGE)
    pf["stage_ord"] = pf.stage.map({s: i for i, s in enumerate(STAGE_ORDER)})
    pf = pf.sort_values(["stage_ord", "agreement"], ascending=[True, False])
    out = pd.DataFrame({"Stage": pf.stage, "Factor": pf.factor.str.replace("_", "+"), "Name": pf.factor.map(NAME),
                        "Pattern": pf.factor.map(PATTERN), "Full": pf.full, "Partial": pf.partial, "Non": pf.non,
                        "N/A": pf.na, "Applicable": pf.n_applicable, "Agreement": pf.agreement.map(f3),
                        "Entropy": pf.entropy.map(f3)})
    save_table(out, "table_B1_per_factor_consistency",
               "Per-factor consistency of the baseline (V1, 27 factors, 111 sites), grouped by journey stage and "
               "sorted by agreement within stage. Agreement = share of applicable site pairs with identical codes; "
               "Entropy = Shannon entropy over {non, partial, full} divided by log 3.", "lllcrrrrrrr")
    return out


def table_b2(ir):
    ir = ir.copy()
    ir["stage_ord"] = ir.factor.map(STAGE).map({s: i for i, s in enumerate(STAGE_ORDER)})
    ir = ir.sort_values(["stage_ord", "factor"])

    def paper(f):
        if f == "F09_F10":
            return f"{PV.TABLE2['F09']}/{PV.TABLE2['F10']}"
        return str(PV.TABLE2[f])
    out = pd.DataFrame({"Factor": ir.factor.str.replace("_", "+"), "Name": ir.factor.map(NAME),
                        "Stage": ir.factor.map(STAGE), "Full": ir.full, "Partial": ir.partial, "Non": ir.non,
                        "N/A": ir.na, "Denominator": ir.denominator,
                        "Rate full+partial (%)": ir.rate_full_plus_partial.map(fpct),
                        "Rate full only (%)": ir.rate_full_only.map(fpct), "Paper Table 2 (%)": ir.factor.map(paper)})
    save_table(out, "table_B2_implementation_rates",
               "Implementation rates in the baseline (V1). Rate full+partial is the paper's definition (N/A "
               "excluded from the denominator); rates are rounded half-up on the exact value; '–' = undefined. "
               "Paper Table 2 shows F09/F10 separately.", "lllrrrrrrrr")
    return out


def max_pair():
    """The site pair that sets the paper's observed maximum (V0), and that maximum."""
    from baseline.metrics import rms_distance
    v0 = load_baseline("V0")
    Draw = rms_distance(v0, "none")
    i, j = np.unravel_index(np.nanargmax(Draw), Draw.shape)
    return f"{str(v0.site[i]).strip()}–{str(v0.site[j]).strip()}", float(np.nanmax(Draw))


def table_b3():
    v0s = pd.read_csv(W / "v0_distance_summary.csv").set_index("scale")
    bs = pd.read_csv(W / "baseline_distance_summary.csv").set_index("scale")
    cv = pd.read_csv(W / "sens_cluster_validation.csv")
    f22 = pd.read_csv(W / "baseline_F22.csv")
    avg = pd.read_csv(T1 / "t1c_table3_average_row.csv")
    t1d = pd.read_csv(T1 / "t1d_discrepancy_table.csv")
    ms = pd.read_csv(W / "baseline_mode_sensitivity.csv")
    rep = v0s.loc["RMS / observed max (paper, V0)"]
    anchor, anchor_raw = max_pair()
    rc = pd.read_csv(W / "p1_rounding_check.csv")
    t3 = rc[rc.table.str.startswith("Table 3")]
    n_t3 = len(t3)
    n_ceil = int(((t3.published_equals_half_up == False) & t3.denominator.gt(0)).sum())  # noqa: E712
    b2, bo = bs.loc["RMS / 2 (baseline)"], bs.loc["RMS / observed max (paper scale)"]

    def cvget(cond, scope, k=None, which=None, col="silhouette"):
        d = cv[(cv.condition == cond) & (cv.scope == scope)]
        d = d[d.k == k] if k is not None else d[d.which == which]
        return d.iloc[0][col]
    v0k3 = cvget("S5-V0", "all sites", 3)
    v1k3 = cvget("S1a", "all sites", 3)
    v1sel = cvget("S1a", "all sites", which="data-selected k", col="k")
    v1sel_s = cvget("S1a", "all sites", which="data-selected k")
    sizes_v0 = ast.literal_eval(cvget("S5-V0", "all sites", 3, col="sizes"))
    sizes_v1 = ast.literal_eval(cvget("S1a", "all sites", 3, col="sizes"))
    sizes_sel = ast.literal_eval(cvget("S1a", "all sites", which="data-selected k", col="sizes"))
    mode_w01 = ms[(ms.scale == "RMS / 2") & (ms.method == "histogram bin width 0.01 (bin centre)")]["mode"].iloc[0]
    exp_avg = avg[(avg.cluster == 3)].set_index("definition")["value"]
    rows = [
        ("Mean pairwise distance", f"{PV.DISTANCE['mean']:.2f}", f"{rep['mean']:.4f}",
         f"{b2['mean']:.3f} (÷2); {bo['mean']:.3f} (÷ observed max)", "baseline = V1; paper scale shown for comparison"),
        ("Median pairwise distance", f"{PV.DISTANCE['median']:.2f}", f"{rep['median']:.4f}",
         f"{b2['median']:.3f} (÷2); {bo['median']:.3f} (÷ observed max)", ""),
        ("Mode pairwise distance", f"{PV.DISTANCE['mode']:.2f}", f"{rep['mode_exact']:.4f}",
         f"{b2['mode_exact']:.3f} (÷2, exact value); {bo['mode_exact']:.3f} (÷ observed max)",
         f"most frequent exact value; 0.01-bin histogram gives {mode_w01:.3f} (÷2): see mode sensitivity"),
        ("Normalisation constant", "observed max", f"{rep['max'] * anchor_raw:.4f} → 1 (pair {anchor})",
         "2 (theoretical max of RMS on codes 1–3)", "constant scaling; partitions identical (tests)"),
        ("Number of clusters", f"{PV.N_CLUSTERS}", "3", f"k = 3 reported; data-selected k = {int(v1sel)}",
         "selected by maximum silhouette, k = 2..10"),
        ("Cluster sizes at k = 3", "/".join(map(str, PV.CLUSTER_SIZES)), "/".join(map(str, sizes_v0)),
         "/".join(map(str, sizes_v1)), "average linkage"),
        ("Cluster sizes at data-selected k", "–", "–", "/".join(map(str, sizes_sel)), ""),
        ("Largest-cluster share (%)", f"{PV.LARGEST_CLUSTER_SHARE_PCT}", f"{sizes_v0[0] / sum(sizes_v0) * 100:.1f}",
         f"{sizes_v1[0] / sum(sizes_v1) * 100:.1f}", "'sites following similar practices'"),
        ("Silhouette at k = 3", "not reported", f"{v0k3:.3f}", f"{v1k3:.3f}", "scale-invariant"),
        ("Silhouette at data-selected k", "not reported", "–", f"{v1sel_s:.3f}", ""),
        ("Table 3 average, Experimental", f"{PV.TABLE3_AVERAGE[2]}",
         f"{exp_avg["mean of ceil'd script values (all 28)"]:.1f}",
         f"{exp_avg['mean of exact rates (defined factors only)']:.1f}",
         "baseline excludes undefined (all-N/A) cells instead of counting them as 0"),
        ("Table 3 cells changed by rounding", "math.ceil", f"{n_ceil} of {n_t3} cells +1 vs half-up",
         "round-half-up on exact rate", "see p1_rounding_check.csv"),
        ("F22 failure rate (%)", f"{PV.F22_FAIL_PCT}", f"{f22.iloc[0]['pct_exact']:.1f} (of {int(f22.iloc[0]['n'])})",
         f"{int(f22.iloc[0]['pct_half_up'])} of all {int(f22.iloc[0]['n'])}; {int(f22.iloc[1]['pct_half_up'])} of {int(f22.iloc[1]['n'])} with an app",
         "two denominators"),
        ("Table 2 values reproduced", "28 factors", f"{int((t1d.metric.str.startswith('T2') & (t1d.match == 'yes')).sum())}/28",
         "see Table B2", "half-up = half-even here (no .5 ties)"),
    ]
    out = pd.DataFrame(rows, columns=["Quantity", "Paper", "Reproduced (authors' method, V0)", "Baseline (V1)", "Note"])
    save_table(out, "table_B3_paper_vs_baseline",
               "Headline numbers: paper, reproduction with the authors' code and data (V0), and the baseline (V1).",
               "lllll")
    return out


def table_b4():
    cv = pd.read_csv(W / "sens_cluster_validation.csv")
    out = pd.DataFrame({"Condition": cv.condition, "Sites": cv.scope, "n": cv.n_sites, "k": cv.k, "Solution": cv.which,
                        "Sizes": cv.sizes.map(lambda s: "/".join(map(str, ast.literal_eval(s)))),
                        "Silhouette": cv.silhouette.map(f3), "Merge gap": cv.gap.map(f3),
                        "Cophenetic (avg)": cv.cophenetic_average.map(f3),
                        "ARI avg–complete": cv.ari_average_complete.map(f3), "ARI avg–Ward": cv.ari_average_ward.map(f3),
                        "Min Jaccard": cv.min_jaccard.map(f3), "Null p (k)": cv.p_at_k.map(f3),
                        "Null p (max over k)": cv.p_max_over_k.map(f3)})
    save_table(out, "table_B4_cluster_validation",
               "Cluster validation (average linkage) for the paper's k = 3 and the silhouette-selected k, for each "
               "sensitivity condition, on all sites and without LGTM/Tailscale. Bootstrap: 500 resamples; null: 500 "
               "column permutations (minimum attainable p = 1/501).", "llrrlllrrrrrrr")
    return out


def table_b5():
    m = pd.read_csv(W / "sens_matrix.csv", keep_default_na=False)
    save_table(m.rename(columns={"id": "ID", "conclusion": "Headline conclusion"}), "table_B5_sensitivity_matrix",
               "Sensitivity matrix: does each headline conclusion hold under each condition? Criteria in "
               "DECISIONS.md (Phase 2); details in sens_matrix_details.csv.", "ll" + "c" * (m.shape[1] - 2))
    return m


# ------------------------------------------------------------------------------ deviation register
def deviation_register():
    met = pd.read_csv(W / "sens_metrics.csv").set_index("condition")
    cv = pd.read_csv(W / "sens_cluster_validation.csv")
    k3 = cv[(cv.scope == "all sites") & (cv.k == 3)].set_index("condition")
    rc = pd.read_csv(W / "p1_rounding_check.csv")
    f22 = pd.read_csv(W / "baseline_F22.csv")
    avg = pd.read_csv(T1 / "t1c_table3_average_row.csv")
    bs = pd.read_csv(W / "baseline_distance_summary.csv").set_index("scale")
    exc = pd.read_csv(config.DATA_DIR / "rule_exceptions.csv")
    v0 = load_baseline("V0")
    n_partial = int((v0.F20 == 2).sum() + (v0.F21 == 2).sum())
    n_rule = n_partial - int(((exc.code == 2)).sum())

    def sz(c):
        return "/".join(map(str, ast.literal_eval(k3.loc[c, "sizes"])))
    t3_changed = int(((rc.table.str.startswith("Table 3")) & (rc.published_equals_half_up == False)).sum())  # noqa: E712
    undefined = int(((rc.table.str.startswith("Table 3")) & rc.denominator.eq(0)).sum())
    exp = avg[avg.cluster == 3].set_index("definition")["value"]
    rows = [
        ("D1", "Factor set", "F09 HSK-Setup and F10 Cross-Device-Setup merged into one factor F09+F10",
         "logically required: the two columns are identical on 111/111 sites, so the same information is counted twice",
         "Fig. B4; tests/test_baseline_data.py; Phase 1 reports/02",
         f"V0 → V1-merge-only: k = 3 sizes {sz('S5-V0')} → {sz('S5-merge')}; mean RMS/2 "
         f"{met.loc['S5-V0', 'dist_mean']:.3f} → {met.loc['S5-merge', 'dist_mean']:.3f}"),
        ("D2", "Factor set", "F20/F21 recoded to 'accepted at login' (partial or full → 3; non → 1)",
         f"logically required: by the paper's stated rule a partial on F20/F21 encodes a failure of F10/F09; "
         f"{n_rule} of {n_partial} partials coincide with that failure, so they duplicate F09+F10",
         "Fig. B4; data/rule_exceptions.csv",
         f"V1-merge-only → V1: k = 3 sizes {sz('S5-merge')} → {sz('S1a')}; mean RMS/2 "
         f"{met.loc['S5-merge', 'dist_mean']:.3f} → {met.loc['S1a', 'dist_mean']:.3f}"),
        ("D3", "Distance scale", "RMS distance divided by its theoretical maximum (2) instead of the observed maximum",
         f"reporting defect: the observed maximum is set by one site pair ({max_pair()[0]}), making values sample-relative",
         "tests/test_metrics.py::test_scalings...; Phase 1 tables/t3e_max_anchor.csv",
         f"clustering unchanged (identical linkage up to scale); mean {bs.loc['RMS / 2 (baseline)', 'mean']:.3f} on the ÷2 "
         f"scale vs {bs.loc['RMS / observed max (paper scale)', 'mean']:.3f} on the paper scale"),
        ("D4", "Reporting", "Per-cluster rates rounded half-up on the exact rate instead of math.ceil",
         "reporting bug: ceiling rounding is not described in the paper and inflates rates",
         "work/p1_rounding_check.csv", f"{t3_changed} of 84 Table 3 cells are 1 point lower; Table 2 unchanged "
         f"(no exact .5 ties, so half-up = half-even)"),
        ("D5", "Reporting", "Undefined rates (no applicable site) shown as '–' and excluded from averages",
         "reporting bug: the script prints 0% for cells where every site is N/A",
         "Phase 1 tables/t1c_table3_average_row.csv",
         f"{undefined} Table 3 cells; Experimental average {exp["mean of ceil'd script values (all 28)"]:.1f} → "
         f"{exp['mean of exact rates (defined factors only)']:.1f}"),
        ("D6", "Reporting (addition)", "Full / partial / non / N/A counts and denominators shown next to the paper's full+partial rate",
         "the paper's rate merges partial with full and hides the denominator", "Table B2", "none on the paper's rate"),
        ("D7", "Reporting (addition)", "F22 failure rate reported for all sites and for sites with an app",
         "49 sites are N/A (no app); the in-text 21% uses all sites as denominator", "work/baseline_F22.csv",
         f"{int(f22.iloc[0]['pct_half_up'])}% of {int(f22.iloc[0]['n'])} vs {int(f22.iloc[1]['pct_half_up'])}% of {int(f22.iloc[1]['n'])}"),
        ("D8", "Analysis (addition)", "Per-factor consistency (agreement, entropy, counts) added next to the distance summaries",
         "the mean distance is close to its marginals-only expectation (Phase 1 H3); per-factor values show where sites agree",
         "Table B1; Fig. B1", "none (addition)"),
        ("D9", "Analysis (addition)", "Cluster validation added (silhouette, gaps, cophenetic r, linkage ARI, bootstrap Jaccard, permutation null)",
         "the paper reports a k = 3 solution without validation", "Table B4; Fig. B3", "k = 3 still reported; see Table B4"),
    ]
    reg = pd.DataFrame(rows, columns=["ID", "Area", "What changed", "Why", "Evidence", "Effect on headline results"])
    L = ["# Deviation register", "",
         "The baseline follows the authors' method (Ramat et al., SOUPS 2026; code and data from Zenodo "
         f"{config.ZENODO_DOI}) except for the deviations below. D1–D5 change the method or its reporting; "
         "D6–D9 only add information. Alternatives not adopted are sensitivity analyses (Table B5), not deviations.", "",
         "Not changed: average linkage, the RMS distance over co-applicable factors, all N/A handling (no structural "
         "recode), the mode definition (most frequent exact value), the 111 sites and all codes except the "
         "derivations D1–D2.", "",
         "| ID | Area | What changed | Why | Evidence | Effect on headline results |", "|---|---|---|---|---|---|"]
    for r in reg.itertuples(index=False):
        L.append("| " + " | ".join(str(x) for x in r) + " |")
    L.append("")
    L.append("Generated by `src/phase2_assets.py` from `baseline/work/`.")
    (config.BASELINE_DIR / "DEVIATIONS.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    save_table(reg, "table_B6_deviation_register", "Deviation register: every departure from the authors' method.",
               "llp{3.5cm}p{4cm}p{3cm}p{4cm}")
    return reg


# ------------------------------------------------------------------------------ figures
def fig_b1(pf):
    pf = pf.copy()
    pf["stage"] = pf.factor.map(STAGE)
    pf["stage_ord"] = pf.stage.map({s: i for i, s in enumerate(STAGE_ORDER)})
    pf = pf.sort_values(["stage_ord", "agreement"], ascending=[False, True]).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(SINGLE, 4.6))
    y = np.arange(len(pf))
    for s in STAGE_ORDER:
        m = pf.stage == s
        ax.hlines(y[m], 0, pf.agreement[m], color=STAGE_COLOR[s], lw=0.8, alpha=0.6)
        ax.scatter(pf.agreement[m], y[m], color=STAGE_COLOR[s], s=14, label=s, zorder=3,
                   marker={"Discovery": "o", "Setup": "s", "Usage": "D", "Deletion": "^"}[s])
    ax.set_yticks(y, [label(f) for f in pf.factor], fontsize=5.5)
    ax.set_xlim(0, 1)
    ax.set_xlabel("Agreement (share of applicable site pairs with identical codes)")
    ax.axvline(0.5, color="0.6", lw=0.5, ls=":")
    ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.09), ncol=4, frameon=False, title="Journey stage", title_fontsize=6)
    ax.set_title("Per-factor agreement, baseline V1 (111 sites)")
    save_fig(fig, "figure_B1_per_factor_agreement")


def spectral_order(D):
    """Spectral seriation: order sites by the Fiedler vector of the similarity graph (no clustering)."""
    S = 1 - D / np.nanmax(D)
    np.fill_diagonal(S, 0)
    L = np.diag(S.sum(1)) - S
    w, V = np.linalg.eigh(L)
    return np.argsort(V[:, 1])


def fig_b2():
    M = pd.read_csv(W / "baseline_rms_theoretical_matrix.csv", index_col=0)
    D = M.to_numpy()
    o = spectral_order(D)
    names = [str(s).strip() for s in M.index[o]]
    fig, ax = plt.subplots(figsize=(FULL, 6.4))
    im = ax.imshow(D[np.ix_(o, o)], cmap="cividis", vmin=0, vmax=1, interpolation="nearest")
    ax.set_xticks(range(len(o)), names, rotation=90, fontsize=3.2)
    ax.set_yticks(range(len(o)), names, fontsize=3.2)
    for i, n in enumerate(names):
        if n in config.OUTLIER_SITES:
            ax.get_xticklabels()[i].set_fontweight("bold")
            ax.get_yticklabels()[i].set_fontweight("bold")
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.01)
    cb.set_label("RMS distance / 2 (0 = identical, 1 = maximal)")
    ax.set_title("Pairwise RMS distance, baseline V1, sites ordered by spectral seriation (no cluster labels)")
    save_fig(fig, "figure_B2_distance_heatmap_seriated")


def fig_b3():
    Z = np.loadtxt(W / "baseline_linkage_average.csv", delimiter=",")
    pk = pd.read_csv(W / "baseline_cv_per_k.csv")
    pkr = pd.read_csv(W / "baseline_residual_cv_per_k.csv")
    names = [str(s).strip() for s in pd.read_csv(W / "baseline_labels.csv").site]
    fig = plt.figure(figsize=(FULL, 5.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], hspace=0.55, wspace=0.28)
    ax0 = fig.add_subplot(gs[0, :])
    k3 = pk.set_index("k").loc[3]
    dendrogram(Z, labels=names, leaf_rotation=90, leaf_font_size=3.2, ax=ax0, color_threshold=0,
               above_threshold_color="0.25")
    for k, ls in ((3, "--"), (int(pk.loc[pk.silhouette.idxmax(), "k"]), ":")):
        r = pk.set_index("k").loc[k]
        ax0.axhline((r.cut_low + r.cut_high) / 2, color=OKABE[5] if k == 3 else OKABE[0], ls=ls, lw=0.8,
                    label=f"cut for k = {k}")
    ax0.set_ylabel("RMS distance / 2")
    ax0.legend(frameon=False, loc="upper right")
    ax0.set_title("(a) Average-linkage dendrogram, baseline V1")
    ax1 = fig.add_subplot(gs[1, 0])
    for d, nm, c, mk in ((pk, "all 111 sites", OKABE[0], "o"), (pkr, "without LGTM/Tailscale", OKABE[1], "s")):
        ax1.fill_between(d.k, d.null_p05, d.null_p95, color=c, alpha=0.15, lw=0)
        ax1.plot(d.k, d.null_mean, color=c, lw=0.7, ls="--")
        ax1.plot(d.k, d.silhouette, color=c, marker=mk, ms=3, lw=1, label=f"observed, {nm}")
    ax1.axhline(0.25, color="0.5", lw=0.5, ls=":")
    ax1.set_xlabel("k")
    ax1.set_ylabel("Silhouette")
    ax1.set_title("(b) Silhouette vs k; band = 5–95% of 500-permutation null")
    ax1.legend(frameon=False)
    ax2 = fig.add_subplot(gs[1, 1])
    for d, nm, c, mk in ((pk, "all 111 sites", OKABE[0], "o"), (pkr, "without LGTM/Tailscale", OKABE[1], "s")):
        ax2.plot(d.k, d.gap, color=c, marker=mk, ms=3, lw=1, label=nm)
    ax2.set_xlabel("k")
    ax2.set_ylabel("Merge-height gap (RMS / 2)")
    ax2.set_title("(c) Range of cut heights giving k clusters")
    ax2.legend(frameon=False)
    save_fig(fig, "figure_B3_dendrogram_k_selection")


def fig_b4():
    v0 = load_baseline("V0")
    pairs = [("F09", "F10"), ("F10", "F20"), ("F09", "F21")]
    fig, axes = plt.subplots(1, 3, figsize=(FULL, 2.3))
    cmap = ListedColormap(plt.get_cmap("cividis")(np.linspace(0.05, 0.95, 256)))
    for ax, (a, b) in zip(axes, pairs):
        ct = pd.crosstab(v0[b], v0[a]).reindex(index=[3, 2, 1], columns=[1, 3], fill_value=0)
        ax.imshow(ct.values, cmap=cmap, vmin=0, vmax=111, aspect="auto")
        for i in range(ct.shape[0]):
            for j in range(ct.shape[1]):
                v = ct.values[i, j]
                ax.text(j, i, str(v), ha="center", va="center", fontsize=7, color="white" if v < 60 else "black")
        ax.set_xticks(range(2), ["1 non", "3 full"])
        ax.set_yticks(range(3), ["3 full", "2 partial", "1 non"])
        ax.set_xlabel(f"{a} {NAME[a]}")
        ax.set_ylabel(f"{b} {NAME[b]}")
    axes[0].set_title("(a) F09 vs F10: identical")
    axes[1].set_title("(b) F20 'partial' follows F10 non-match")
    axes[2].set_title("(c) F21 'partial' follows F09 non-match")
    fig.tight_layout()
    save_fig(fig, "figure_B4_dependency_crosstabs")


def main():
    config.ensure_dirs()
    pf = pd.read_csv(W / "baseline_per_factor.csv")
    ir = pd.read_csv(W / "baseline_implementation_rates.csv")
    ir["rate_full_plus_partial"] = ir["rate_full_plus_partial"].astype("Int64")
    ir["rate_full_only"] = ir["rate_full_only"].astype("Int64")
    table_b1(pf); table_b2(ir); table_b3(); table_b4(); table_b5(); deviation_register()
    fig_b1(pf); fig_b2(); fig_b3(); fig_b4()
    print("phase2_assets done")


if __name__ == "__main__":
    main()
