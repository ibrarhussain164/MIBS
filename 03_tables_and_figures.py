"""
Multi-Imputation Bootstrap Stacking (MIBS)
Tables and figures of the benchmark study from the output of 01_benchmark_study.R
and 02_pbc_application.R.

Produces (LaTeX row fragments in ./tables, figures in ./figures):
  Tables 3-4   mean rank of each method per missing proportion with Kendall's W
  Tables S3-S4 per-dataset C-index and IBS, mean (SD)
  Table S5     MIBS versus the equal-weight ablation MIBS-Mean
  Table S6     single-core computation time (benchmark study and PBC application)
  Figures 2-4 and S1-S3   C-index per dataset and missing proportion, per base learner

Usage:
  python3 03_tables_and_figures.py <surv_mibs_1_datasets folder> <surv_mibs_3_natural_pbc folder>
"""
import os
import sys

import matplotlib as mpl
import numpy as np
import pandas as pd
from scipy.stats import chi2

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

DIR_A = sys.argv[1] if len(sys.argv) > 1 else "results/surv_mibs_1_datasets"
DIR_N = sys.argv[2] if len(sys.argv) > 2 else "results/surv_mibs_3_natural_pbc"
os.makedirs("tables", exist_ok=True)
os.makedirs("figures", exist_ok=True)

LEARNERS = ["CoxPH", "GBM", "SurvKNN"]
MECHANISMS = ["MAR", "MCAR"]
DATASETS = ["WHAS500", "GBSG2", "MGUS2", "WIHS", "Colon", "HeartFailure"]
METHODS = ["MIBS_Ridge", "MIE_SE", "PMM", "RF", "CART", "NORM", "MIDASTOUCH", "KNNSI", "MeanSI"]
LABEL = {"MIBS_Ridge": "MIBS (proposed)", "MIE_SE": "MIE-SE", "PMM": "MICE-PMM", "RF": "MICE-RF",
         "CART": "MICE-CART", "NORM": "MICE-NORM", "MIDASTOUCH": "MICE-Midastouch",
         "KNNSI": "kNN imputation", "MeanSI": "Mean imputation"}
SHORT = {"MIBS_Ridge": "MIBS", "MIE_SE": "MIE-SE", "PMM": "PMM", "RF": "RF", "CART": "CART",
         "NORM": "NORM", "MIDASTOUCH": "Midastouch", "KNNSI": "kNN", "MeanSI": "Mean"}
COLOR = {"MIBS_Ridge": "#0000FF", "MIE_SE": "#000000", "PMM": "#BEBEBE", "RF": "#90EE90",
         "CART": "#FFB6C1", "NORM": "#ADD8E6", "MIDASTOUCH": "#A52A2A", "KNNSI": "#006400",
         "MeanSI": "#FF0000"}

raw = pd.read_csv(os.path.join(DIR_A, "A_raw_results.csv"))
RATES = sorted(raw.MissRate.unique())
res = raw[raw.Method.isin(METHODS)]
# mean over the five splits of each dataset, learner, mechanism, proportion and method
cell = (res.groupby(["Dataset", "Classifier", "MissMech", "MissRate", "Method"])[["Cindex", "IBS"]]
        .mean().reset_index())


def kendall_w(rank_matrix):
    """Kendall's W and Friedman p for a (methods x judges) rank matrix."""
    n, m = rank_matrix.shape
    s = ((rank_matrix.sum(axis=1) - m * (n + 1) / 2) ** 2).sum()
    w = 12 * s / (m ** 2 * (n ** 3 - n))
    stat = m * (n - 1) * w
    return w, chi2.sf(stat, n - 1)


def mean_ranks(learner, mechanism, measure, rate):
    """Mean rank of each method over the six datasets (rank 1 = best)."""
    d = cell[(cell.Classifier == learner) & (cell.MissMech == mechanism) & (cell.MissRate == rate)]
    wide = d.pivot(index="Method", columns="Dataset", values=measure).reindex(METHODS)
    ranks = wide.rank(ascending=(measure == "IBS"))
    w, p = kendall_w(ranks.values)
    return ranks.mean(axis=1), w, p


def fmt_p(p):
    return "$<$0.001" if p < 0.001 else f"{p:.3f}"


# ---------------------------------------------------------------- Tables 3 and 4
for measure in ["Cindex", "IBS"]:
    rows = []
    for learner in LEARNERS:
        rows.append(f"\\multicolumn{{12}}{{l}}{{\\textit{{{learner}}}}} \\\\")
        for mechanism in MECHANISMS:
            for i, rate in enumerate(RATES):
                mr, w, p = mean_ranks(learner, mechanism, measure, rate)
                vals = [f"\\textbf{{{mr[m]:.2f}}}" if np.isclose(mr[m], mr.min()) else f"{mr[m]:.2f}"
                        for m in METHODS]
                lead = (mechanism if i == 0 else "") + f" & {int(rate * 100)}\\%"
                rows.append(lead + " & " + " & ".join(vals) + f" & {w:.2f} & {fmt_p(p)} \\\\")
            if mechanism == "MAR":
                rows.append(r"\addlinespace[2pt]")
        if learner != LEARNERS[-1]:
            rows.append(r"\midrule")
    with open(f"tables/table_rank_{measure}.tex", "w") as f:
        f.write("\n".join(rows) + "\n")

# ---------------------------------------------------------------- Tables S3 and S4
for measure in ["Cindex", "IBS"]:
    blocks = []
    for learner in LEARNERS:
        rows = [f"\\multicolumn{{7}}{{l}}{{\\textit{{{learner}}}}} \\\\"]
        for m in METHODS:
            vals = []
            for ds in DATASETS:
                sub = res[(res.Dataset == ds) & (res.Classifier == learner)]
                v = sub[sub.Method == m].groupby(["MissMech", "MissRate", "Split"])[measure].mean()
                all_means = sub.groupby("Method")[measure].mean()
                best = all_means.max() if measure == "Cindex" else all_means.min()
                txt = f"{v.mean():.3f}"
                vals.append((f"\\textbf{{{txt}}}" if np.isclose(v.mean(), best) else txt) + f" ({v.std():.3f})")
            rows.append(LABEL[m] + " & " + " & ".join(vals) + r" \\")
        blocks.append("\n".join(rows))
    with open(f"tables/table_supp_dataset_{measure}.tex", "w") as f:
        f.write("\n\\midrule\n".join(blocks) + "\n")

# ---------------------------------------------------------------- Table S5
dl = raw.groupby(["Dataset", "Classifier", "Method"])[["Cindex", "IBS"]].mean().reset_index()
rows = []
for learner in LEARNERS:
    for measure, name in [("Cindex", "C-index"), ("IBS", "IBS")]:
        a = dl[(dl.Classifier == learner) & (dl.Method == "MIBS_Ridge")].set_index("Dataset")[measure]
        b = dl[(dl.Classifier == learner) & (dl.Method == "MIBS_Mean")].set_index("Dataset")[measure]
        diff = (a - b) if measure == "Cindex" else (b - a)
        sign = "+" if diff.mean() >= 0 else "$-$"
        rows.append(f"{learner} & {name} & {a.mean():.3f} ({a.std():.3f}) & {b.mean():.3f} ({b.std():.3f}) & "
                    f"{sign}{abs(diff.mean()):.4f} ({diff.std():.4f}) & {int((diff > 0).sum())} \\\\")
with open("tables/table_supp_ridge_vs_mean.tex", "w") as f:
    f.write("\n".join(rows) + "\n")

# ---------------------------------------------------------------- Table S6
def load_time(path):
    t = pd.read_csv(path)
    return {(r.Method, r.Classifier): r.Sec_total for r in t.itertuples()}


time_a = load_time(os.path.join(DIR_A, "A_method_time.csv"))
time_n = load_time(os.path.join(DIR_N, "N_method_time.csv"))
rows = []
for m in METHODS:
    a = [time_a[(m, c)] for c in LEARNERS]
    n = [time_n[(m, c)] for c in LEARNERS]
    rows.append(LABEL[m] + " & " + " & ".join(f"{v:.1f}" for v in a) + f" & \\textbf{{{np.mean(a):.1f}}} & "
                + " & ".join(f"{v:.1f}" for v in n) + f" & \\textbf{{{np.mean(n):.1f}}} \\\\")
with open("tables/table_supp_time.tex", "w") as f:
    f.write("\n".join(rows) + "\n")

# ---------------------------------------------------------------- Figures 2-4 and S1-S3
mpl.rcParams.update({"font.family": "serif", "font.serif": ["TeX Gyre Termes", "Times New Roman", "Liberation Serif"],
                     "font.size": 13, "mathtext.fontset": "stix", "axes.linewidth": 1.1,
                     "axes.edgecolor": "black"})
DODGE = 0.085
summary = res.groupby(["Dataset", "Classifier", "MissMech", "MissRate", "Method"]).Cindex.agg(["mean", "std"])
for mechanism in MECHANISMS:
    for learner in LEARNERS:
        fig, axes = plt.subplots(2, 3, figsize=(15, 9.2))
        for k, (ax, ds) in enumerate(zip(axes.flat, DATASETS)):
            for i in range(len(RATES)):
                if i % 2 == 0:
                    ax.axvspan(i - 0.5, i + 0.5, color="#F3F3F3", zorder=0, lw=0)
            for j, m in enumerate(METHODS):
                off = (j - (len(METHODS) - 1) / 2) * DODGE
                main = m == "MIBS_Ridge"
                alpha = 1 if main else 0.75
                for i, rate in enumerate(RATES):
                    mu, sd = summary.loc[(ds, learner, mechanism, rate, m)]
                    x = i + off
                    ax.plot([x, x], [mu - sd, mu + sd], color=COLOR[m], lw=2.2 if main else 1.5,
                            alpha=alpha, zorder=2 + main)
                    for y in (mu - sd, mu + sd):
                        ax.plot([x - 0.022, x + 0.022], [y, y], color=COLOR[m], lw=1.3, alpha=alpha, zorder=2 + main)
                    ax.plot(x, mu, "o", ms=9.5 if main else 6.8, color=COLOR[m],
                            mec="black" if main else "white", mew=1.2 if main else 0.8, zorder=4 + main)
            ax.set_xlim(-0.5, len(RATES) - 0.5)
            ax.set_xticks(range(len(RATES)))
            ax.set_xticklabels([f"{int(r * 100)}%" for r in RATES], fontweight="bold")
            ax.tick_params(axis="x", length=0)
            ax.grid(True, axis="y", color="#DADADA", lw=0.8)
            ax.set_axisbelow(True)
            ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=8, steps=[1, 2, 5, 10]))
            ax.yaxis.set_major_formatter(mpl.ticker.FormatStrFormatter("%.2f"))
            ax.set_title(ds, fontsize=12.5, fontweight="bold")
            ax.text(0.0, 1.03, f"({'ABCDEF'[k]})", transform=ax.transAxes, fontsize=12.5,
                    fontweight="bold", ha="left", va="bottom")
            if k % 3 == 0:
                ax.set_ylabel("Average C-index (+/- SD)", fontweight="bold")
            if k >= 3:
                ax.set_xlabel("Missing Percentage", fontweight="bold", fontsize=12)
        handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=COLOR[m],
                          markersize=12 if m == "MIBS_Ridge" else 10.5,
                          markeredgecolor="black" if m == "MIBS_Ridge" else COLOR[m],
                          markeredgewidth=1.2, label=SHORT[m]) for m in METHODS]
        fig.legend(handles=handles, loc="lower center", ncol=len(METHODS), frameon=False,
                   bbox_to_anchor=(0.5, 0.0), title="Method", prop={"weight": "bold", "size": 12},
                   title_fontproperties={"weight": "bold", "size": 13}, handletextpad=0.3, columnspacing=1.4)
        fig.tight_layout(rect=(0, 0.075, 1, 1), h_pad=2.2, w_pad=1.5)
        for ext in ["pdf", "png"]:
            fig.savefig(f"figures/Fig_exp1_Cindex_{learner}_{mechanism}.{ext}",
                        dpi=300 if ext == "png" else None, bbox_inches="tight")
        plt.close(fig)

print("Tables written to ./tables and figures to ./figures")
