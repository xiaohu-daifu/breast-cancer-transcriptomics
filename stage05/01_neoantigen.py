"""
Stage 5: Correlate neoantigen burden and TMB with the C1-C6 immune subtypes.

Tests whether the immune-hot C2 (IFN-gamma dominant) subtype is also the
neoantigen-burdened subtype, using the published neoantigen / TMB / aneuploidy
values from the Thorsson supplementary.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import kruskal, mannwhitneyu


PROJECT_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_ROOT / "stage04" / "results"
FIGURES_DIR = PROJECT_ROOT / "stage05" / "figures"
FIGURES_DIR.mkdir(exist_ok=True)

SUBTYPE_COLORS = {
    "C1": "#1f77b4", "C2": "#ff7f0e", "C3": "#2ca02c",
    "C4": "#d62728", "C5": "#9467bd", "C6": "#8c564b",
}


def save(name):
    plt.tight_layout()
    plt.savefig(FIGURES_DIR / name, dpi=300, bbox_inches="tight")
    plt.close()


def cliffs_delta(x, y):
    """Cliff's delta effect size (range -1 to 1; 0 = no effect)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n, m = len(x), len(y)
    gt = (x[:, None] > y[None, :]).sum()
    lt = (x[:, None] < y[None, :]).sum()
    return (gt - lt) / (n * m)


def epsilon_squared(H, n):
    """Epsilon-squared effect size for a Kruskal-Wallis H statistic."""
    return H / (n - 1)


def bh_adjust(pvals):
    """Benjamini-Hochberg FDR correction for a set of p-values."""
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    order = np.argsort(pvals)
    adj_sorted = pvals[order] * n / np.arange(1, n + 1)
    adj_sorted = np.minimum.accumulate(adj_sorted[::-1])[::-1]
    adjusted = np.empty(n)
    adjusted[order] = adj_sorted
    return np.minimum(adjusted, 1.0)


df = pd.read_csv(RESULTS_DIR / "thorsson_c1c6_labels_brca.csv")
# Primary tumors only (exclude normal-adjacent tissue).
df = df[df["TCGA Subtype"].isin(
    ["BRCA.LumA", "BRCA.LumB", "BRCA.Basal", "BRCA.Her2"]
)]

# Keep samples with a valid subtype and complete genomic values.
valid = df[df["Immune Subtype"].isin(SUBTYPE_COLORS)].copy()
valid["Neoantigen burden"] = valid["SNV Neoantigens"] + valid["Indel Neoantigens"]

present = [s for s in SUBTYPE_COLORS if s in valid["Immune Subtype"].unique()]
print(f"Samples: {len(valid)}; subtypes present: {present}\n")

METRICS = {
    "Neoantigen burden": "Neoantigen burden (SNV + indel)",
    "Nonsilent Mutation Rate": "TMB (nonsilent mut/Mb)",
    "Aneuploidy Score": "Aneuploidy score",
}

# ---------------------------------------------------------------------------
# Kruskal-Wallis across subtypes
# ---------------------------------------------------------------------------

print("=== Kruskal-Wallis across subtypes ===\n")
for col, label in METRICS.items():
    groups = [
        valid.loc[valid["Immune Subtype"] == s, col].dropna() for s in present
    ]
    h, p = kruskal(*groups)
    n = sum(len(g) for g in groups)
    print(f"{label}: H = {h:.1f}, p = {p:.2e}, epsilon^2 = {epsilon_squared(h, n):.3f}")


# Pairwise Mann-Whitney U: C2 vs each other subtype

print("\n=== Pairwise Mann-Whitney U: C2 vs others (BH-corrected) ===\n")

c2 = valid[valid["Immune Subtype"] == "C2"]

for col, label in METRICS.items():
    c2_vals = c2[col].dropna()
    others = [s for s in present if s != "C2"]
    rows = []
    for s in others:
        other = valid.loc[valid["Immune Subtype"] == s, col].dropna()
        u, p = mannwhitneyu(c2_vals, other, alternative="two-sided")
        d = cliffs_delta(c2_vals.to_numpy(), other.to_numpy())
        rows.append((s, p, d, other.median()))
    padj = bh_adjust([r[1] for r in rows])
    print(f"{label}:")
    for (s, p, d, med), pa in zip(rows, padj):
        direction = "higher" if c2_vals.median() > med else "lower"
        print(f"  C2 vs {s}: C2 median {c2_vals.median():.1f} vs {med:.1f} ({direction}); p = {p:.2e} (BH {pa:.2e}); Cliff's delta = {d:+.2f}")
    print()


# Box plots
# ---------------------------------------------------------------------------

fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))

for ax, (col, label) in zip(axes, METRICS.items()):
    plot = valid[["Immune Subtype", col]].dropna()
    sns.boxplot(
        data=plot, x="Immune Subtype", y=col, order=present,
        hue="Immune Subtype", palette=[SUBTYPE_COLORS[s] for s in present],
        legend=False, ax=ax,
    )
    ax.set_title(label)
    ax.set_xlabel("Immune subtype")
    ax.set_ylabel("")

plt.suptitle("Genomic burden by C1-C6 immune subtype (TCGA-BRCA)", y=1.02)
save("neoantigen_by_subtype.png")

print("Saved figure to", FIGURES_DIR)
