"""
Stage 6: Immunotherapy-response signatures.

Scores the known immunotherapy-response signatures (T-cell-inflamed GEP,
IFN-gamma, PD-L1) from the TCGA-BRCA expression and tests whether the
immune-hot C2 subtype is also the immunotherapy-responsive subtype.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import kruskal, mannwhitneyu


PROJECT_ROOT = Path(__file__).resolve().parent.parent

EXPRESSION_PATH = PROJECT_ROOT / "data" / "tcga_brca" / "expression.csv.gz"
LABELS_PATH = (
    PROJECT_ROOT / "stage04" / "results" / "thorsson_c1c6_labels_brca.csv"
)
FIGURES_DIR = PROJECT_ROOT / "stage06" / "figures"
RESULTS_DIR = PROJECT_ROOT / "stage06" / "results"

SUBTYPES = ["C1", "C2", "C3", "C4", "C5", "C6"]
SUBTYPE_COLORS = {
    "C1": "#1f77b4", "C2": "#ff7f0e", "C3": "#2ca02c",
    "C4": "#d62728", "C5": "#9467bd", "C6": "#8c564b",
}

# Gene symbol -> Entrez ID.
GENE_ENTREZ = {
    "CCL5": 6352, "CD27": 939, "CD274": 29126, "CD276": 80381,
    "CD8A": 925, "CMKLR1": 1240, "CXCL9": 4283, "CXCL10": 3627,
    "CXCR6": 10663, "HLA-DQA1": 3117, "HLA-DRB1": 3123, "HLA-DRA": 3122,
    "HLA-E": 3133, "IDO1": 3620, "IFNG": 3458, "LAG3": 3902,
    "NKG7": 4818, "PDCD1LG2": 80380, "PSMB10": 5699, "STAT1": 6772,
    "TIGIT": 201633,
}

GEP_GENES = [
    "CCL5", "CD27", "CD274", "CD276", "CD8A", "CMKLR1", "CXCL9", "CXCR6",
    "HLA-DQA1", "HLA-DRB1", "HLA-E", "IDO1", "LAG3", "NKG7", "PDCD1LG2",
    "PSMB10", "STAT1", "TIGIT",
]
IFNG_GENES = ["IDO1", "CXCL10", "CXCL9", "HLA-DRA", "STAT1", "IFNG"]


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



# 1. Load expression + labels

expr = pd.read_csv(EXPRESSION_PATH, index_col=0)
expr = np.log2(expr + 1)
expr.columns = [c[:12] for c in expr.columns]  # sample -> patient

labels = pd.read_csv(LABELS_PATH)
labels = labels[['TCGA Participant Barcode', 'Immune Subtype', 'TCGA Subtype']].rename(
    columns={'TCGA Participant Barcode': 'patient'}
)
# Primary tumors only (exclude normal-adjacent tissue).
labels = labels[labels['TCGA Subtype'].isin(
    ['BRCA.LumA', 'BRCA.LumB', 'BRCA.Basal', 'BRCA.Her2']
)]

# 2. Verify gene mapping + score signatures


def signature_score(genes):
    """Geometric mean of the genes' expression (log2 space: mean of log2)."""
    entrez = []
    missing = []
    for g in genes:
        e = GENE_ENTREZ[g]
        if e in expr.index:
            entrez.append(e)
        else:
            missing.append(g)
    if missing:
        print(f"  (missing from expression: {missing})")
    return expr.loc[entrez].mean(axis=0)


print("Signature gene coverage:")
print("GEP:", end=" ")
gep = signature_score(GEP_GENES)
print("IFN-gamma:", end=" ")
ifng = signature_score(IFNG_GENES)
pdl1 = expr.loc[GENE_ENTREZ["CD274"]] if GENE_ENTREZ["CD274"] in expr.index else None
print("PD-L1 (CD274):", "present" if pdl1 is not None else "MISSING")

# ---------------------------------------------------------------------------
# 3. Merge with C1-C6 labels
# ---------------------------------------------------------------------------

scores = pd.DataFrame({
    "patient": expr.columns,
    "GEP": gep.values,
    "IFN_gamma": ifng.values,
    "PDL1": pdl1.values,
})
df = scores.merge(labels, on="patient")
df = df[df["Immune Subtype"].isin(SUBTYPES)]
print(f"\nSamples with subtype: {len(df)}")

present = sorted(df["Immune Subtype"].unique())

# ---------------------------------------------------------------------------
# 4. Statistical tests
# ---------------------------------------------------------------------------

for col, label in [("GEP", "T-cell-inflamed GEP"), ("IFN_gamma", "IFN-gamma"), ("PDL1", "PD-L1")]:
    groups = [df.loc[df["Immune Subtype"] == s, col].dropna() for s in present]
    h, p = kruskal(*groups)
    n = sum(len(g) for g in groups)
    print(f"\n{label}: Kruskal-Wallis H={h:.1f}, p={p:.2e}, epsilon^2={epsilon_squared(h, n):.3f}")
    c2 = df[df["Immune Subtype"] == "C2"][col]
    others = [s for s in present if s != "C2"]
    rows = []
    for s in others:
        other = df[df["Immune Subtype"] == s][col]
        _, pw = mannwhitneyu(c2, other, alternative="two-sided")
        d = cliffs_delta(c2.to_numpy(), other.to_numpy())
        rows.append((s, pw, d, other.median()))
    padj = bh_adjust([r[1] for r in rows])
    for (s, pw, d, med), pa in zip(rows, padj):
        print(f"  C2 ({c2.median():.2f}) vs {s} ({med:.2f}): p={pw:.2e} (BH {pa:.2e}); Cliff's delta={d:+.2f}")


# 5. Box plots
# ---------------------------------------------------------------------------

fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))
for ax, (col, label) in zip(axes, [("GEP", "T-cell-inflamed GEP"), ("IFN_gamma", "IFN-gamma"), ("PDL1", "PD-L1")]):
    sns.boxplot(
        data=df, x="Immune Subtype", y=col, order=present,
        hue="Immune Subtype", palette=[SUBTYPE_COLORS[s] for s in present],
        legend=False, ax=ax,
    )
    ax.set_title(label)
    ax.set_xlabel("Immune subtype")
    ax.set_ylabel("log2 expression (mean)")

plt.suptitle("Immunotherapy-response signatures by C1-C6 subtype (TCGA-BRCA)", y=1.02)
save("immunotherapy_signatures.png")

# ---------------------------------------------------------------------------
# 6. Save
# ---------------------------------------------------------------------------

df.to_csv(RESULTS_DIR / "c1c6_immunotherapy_scores.csv", index=False)
print(f"\nSaved scores to {RESULTS_DIR / 'c1c6_immunotherapy_scores.csv'}")
