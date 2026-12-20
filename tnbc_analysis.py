"""
TNBC expression analysis on public TCGA-BRCA data.

Compares SPP1, LOX, FN1 and COL5A1 between three breast cancer groups
(ER-positive, HER2-positive, triple-negative) with pairwise Mann-Whitney U
tests and Benjamini-Hochberg correction.

Put the two input files in the data/ folder and check the CONFIG block below.
"""
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

# ----------------------------- CONFIG ---------------------------------
EXPRESSION_FILE = "data/expression.tsv"   # genes in rows (symbols), samples in columns
CLINICAL_FILE = "data/clinical.tsv"       # samples in rows
SAMPLE_COL = "sampleID"                   # sample ID column in the clinical file
ER_COL = "ER_Status_nature2012"           # change if your file uses other names
PR_COL = "PR_Status_nature2012"
HER2_COL = "HER2_Final_Status_nature2012"
POSITIVE = "Positive"
NEGATIVE = "Negative"
GENES = ["SPP1", "LOX", "FN1", "COL5A1"]
OUT_DIR = Path("results")
# -----------------------------------------------------------------------


def assign_groups(clin: pd.DataFrame) -> pd.Series:
    er, pr, her2 = clin[ER_COL], clin[PR_COL], clin[HER2_COL]
    group = pd.Series(np.nan, index=clin.index, dtype="object")
    group[(er == POSITIVE) & (her2 == NEGATIVE)] = "ER-positive"
    group[her2 == POSITIVE] = "HER2-positive"
    group[(er == NEGATIVE) & (pr == NEGATIVE) & (her2 == NEGATIVE)] = "TNBC"
    return group


def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    return out


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    expr = pd.read_csv(EXPRESSION_FILE, sep="\t", index_col=0)
    clin = pd.read_csv(CLINICAL_FILE, sep="\t", index_col=SAMPLE_COL)

    missing = [g for g in GENES if g not in expr.index]
    if missing:
        raise SystemExit(f"Genes not found in expression file: {missing}")

    groups = assign_groups(clin).dropna()
    shared = groups.index.intersection(expr.columns)
    groups = groups.loc[shared]
    data = expr.loc[GENES, shared].T.astype(float)
    data["group"] = groups

    print("Samples per group:")
    print(data["group"].value_counts().to_string(), "\n")

    rows = []
    for gene in GENES:
        for a, b in combinations(["ER-positive", "HER2-positive", "TNBC"], 2):
            x = data.loc[data["group"] == a, gene]
            y = data.loc[data["group"] == b, gene]
            stat, p = mannwhitneyu(x, y, alternative="two-sided")
            rows.append({
                "gene": gene, "group_a": a, "group_b": b,
                "n_a": len(x), "n_b": len(y),
                "median_a": x.median(), "median_b": y.median(),
                "median_diff_b_minus_a": y.median() - x.median(),
                "p_value": p,
            })
    res = pd.DataFrame(rows)
    res["p_adj_BH"] = benjamini_hochberg(res["p_value"].to_numpy())
    res["significant_adj_0.05"] = res["p_adj_BH"] < 0.05
    res.to_csv(OUT_DIR / "pairwise_tests.csv", index=False)
    print(res.round(4).to_string(index=False))

    order = ["ER-positive", "HER2-positive", "TNBC"]
    fig, axes = plt.subplots(1, len(GENES), figsize=(3.2 * len(GENES), 3.8), sharey=False)
    for ax, gene in zip(np.atleast_1d(axes), GENES):
        vals = [data.loc[data["group"] == g, gene].dropna() for g in order]
        ax.boxplot(vals, showfliers=False)
        ax.set_xticks(range(1, len(order) + 1))
        ax.set_xticklabels(order, rotation=30, ha="right")
        ax.set_title(gene)
        ax.set_ylabel("log2 expression")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "expression_by_subtype.png", dpi=200)
    print(f"\nSaved results to {OUT_DIR}/")


if __name__ == "__main__":
    main()
