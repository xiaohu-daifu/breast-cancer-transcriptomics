"""
Stage 4, Phase 14: pair-flip rate of the classifier's gene-pair features.

Quantifies how many of the ImmuneSubtypeClassifier's 99 rank-based pair features
(gene_a > gene_b) flip their majority ordering between the TCGA (RNA-seq) and
METABRIC (microarray) platforms. This is the direct quantity the classifier
uses, and the flip rate is the mechanistic explanation for the C4 collapse.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_ROOT / "stage04" / "results"
FIGURES_DIR = PROJECT_ROOT / "stage04" / "figures"
FIGURES_DIR.mkdir(exist_ok=True)

PAIRS = RESULTS_DIR / "classifier_pairs.csv"
GENES = RESULTS_DIR / "classifier_model_genes.csv"
TCGA_EXPR = PROJECT_ROOT / "data" / "tcga_brca" / "expression.csv.gz"
METABRIC_EXPR = PROJECT_ROOT / "data" / "metabric" / "expression.csv.gz"

# 1. Load the 99 pairs + gene map (symbol -> Entrez).
pairs = pd.read_csv(PAIRS)
genes = pd.read_csv(GENES)
symbol_to_entrez = dict(zip(genes["Symbol"].astype(str), genes["Entrez"].astype(str)))

# 2. Load expression (Entrez-indexed, samples in columns).
tcga = pd.read_csv(TCGA_EXPR, index_col=0)
metabric = pd.read_csv(METABRIC_EXPR, index_col=0)
tcga.index = tcga.index.astype(str)
metabric.index = metabric.index.astype(str)


def fraction_a_greater_b(expr, ea, eb):
    """Fraction of samples where gene_a > gene_b (raw, monotonic-invariant)."""
    if ea not in expr.index or eb not in expr.index:
        return np.nan
    a = expr.loc[ea].to_numpy(float)
    b = expr.loc[eb].to_numpy(float)
    return (a > b).mean()


# 3. Per-pair ordering fraction in each cohort.
rows = []
for _, row in pairs.iterrows():
    ea = symbol_to_entrez.get(str(row["gene_a"]))
    eb = symbol_to_entrez.get(str(row["gene_b"]))
    if ea is None or eb is None:
        continue
    rows.append((
        str(row["gene_a"]), str(row["gene_b"]),
        fraction_a_greater_b(tcga, ea, eb),
        fraction_a_greater_b(metabric, ea, eb),
    ))

df = pd.DataFrame(rows, columns=["gene_a", "gene_b", "f_tcga", "f_metabric"])
df = df.dropna()

# Majority direction per cohort, and whether it flips.
df["dir_tcga"] = df["f_tcga"] > 0.5
df["dir_metabric"] = df["f_metabric"] > 0.5
df["flips"] = df["dir_tcga"] != df["dir_metabric"]

# "Ambiguous" pairs: within 0.1 of 0.5 in either cohort (near-ties).
df["ambiguous"] = (df[["f_tcga", "f_metabric"]] - 0.5).abs().min(axis=1) < 0.1

n = len(df)
n_flip = df["flips"].sum()
n_amb = df["ambiguous"].sum()

print(f"Pairs evaluated: {n}")
print(f"Pairs that flip majority direction: {n_flip} ({n_flip / n:.1%})")
print(f"Pairs near-ambiguous (within 0.1 of 0.5): {n_amb} ({n_amb / n:.1%})")

# 4. Figure: scatter of per-pair ordering fractions.
plt.figure(figsize=(6.2, 6))
plt.scatter(df["f_tcga"], df["f_metabric"],
            c=df["flips"].map({True: "#d62728", False: "#1f77b4"}),
            s=28, alpha=0.75)
plt.plot([0, 1], [0, 1], "k--", linewidth=1, label="no flip")
plt.axhline(0.5, color="gray", linewidth=0.5, alpha=0.5)
plt.axvline(0.5, color="gray", linewidth=0.5, alpha=0.5)
plt.xlabel("Fraction of TCGA samples with gene_a > gene_b")
plt.ylabel("Fraction of METABRIC samples with gene_a > gene_b")
plt.title(f"Pair-feature ordering across platforms\n({n_flip}/{n} pairs flip)")
plt.legend(["no flip", "flip"], loc="best")
plt.tight_layout()
plt.savefig(FIGURES_DIR / "pair_flip_rate.png", dpi=300, bbox_inches="tight")
plt.close()

df.to_csv(RESULTS_DIR / "pair_flip_rate.csv", index=False)
print(f"Saved figure to {FIGURES_DIR / 'pair_flip_rate.png'}")
print(f"Saved table to {RESULTS_DIR / 'pair_flip_rate.csv'}")
