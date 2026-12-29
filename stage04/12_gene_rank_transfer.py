"""
Stage 4, Phase 12: Explain the transferability failure via gene-order instability.

The ImmuneSubtypeClassifier uses rank-based pair features (gene_A > gene_B) over
101 genes. This script quantifies how well the relative abundance (rank) of those
101 genes is preserved between the TCGA RNA-seq platform and the METABRIC
microarray platform, as a proxy for why the pair orderings flip and the
classifier collapses to C4 on METABRIC.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


PROJECT_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_ROOT / "stage04" / "results"
FIGURES_DIR = PROJECT_ROOT / "stage04" / "figures"
FIGURES_DIR.mkdir(exist_ok=True)

TCGA_EXPR = PROJECT_ROOT / "data" / "tcga_brca" / "expression.csv.gz"
METABRIC_EXPR = PROJECT_ROOT / "data" / "metabric" / "expression.csv.gz"
GENES = RESULTS_DIR / "classifier_model_genes.csv"

# 1. Load the 101 model genes (Entrez IDs).
genes = pd.read_csv(GENES)
entrez = genes["Entrez"].astype(str).tolist()

# 2. Load expression (Entrez-indexed, samples in columns).
tcga = pd.read_csv(TCGA_EXPR, index_col=0)
metabric = pd.read_csv(METABRIC_EXPR, index_col=0)

# 3. Per-gene median expression in each cohort (rank is scale-invariant).
def median_by_entrez(expr, entrez):
    idx = expr.index.astype(str)
    medians = {}
    for e in entrez:
        if e in set(idx):
            medians[e] = expr.loc[expr.index.astype(str) == e].median(axis=1).iloc[0]
        else:
            medians[e] = np.nan
    return pd.Series(medians)

tcga_med = median_by_entrez(tcga, entrez)
meta_med = median_by_entrez(metabric, entrez)

# Keep genes present in both cohorts.
valid = tcga_med.notna() & meta_med.notna()
print(f"Genes present in both cohorts: {valid.sum()} / {len(entrez)}")

# 4. Rank genes within each cohort and correlate.
tcga_rank = tcga_med[valid].rank()
meta_rank = meta_med[valid].rank()
rho, p = spearmanr(tcga_rank, meta_rank)
print(f"Spearman rank correlation (TCGA vs METABRIC, n={valid.sum()}): "
      f"rho = {rho:.3f}, p = {p:.2e}")

# 5. Scatter of ranks.
plt.figure(figsize=(6, 6))
plt.scatter(tcga_rank, meta_rank, s=30, alpha=0.7, color="#1f77b4")
plt.plot([1, 101], [1, 101], "k--", linewidth=1, label="perfect agreement")
plt.xlabel("TCGA (RNA-seq) expression rank")
plt.ylabel("METABRIC (microarray) expression rank")
plt.title("Expression-rank agreement of the 101 classifier genes")
plt.text(0.05, 0.95, f"Spearman rho = {rho:.2f}",
         transform=plt.gca().transAxes, va="top", fontsize=12)
plt.legend(loc="lower right")
plt.tight_layout()
plt.savefig(FIGURES_DIR / "gene_rank_transfer.png", dpi=300, bbox_inches="tight")
plt.close()

print(f"Saved figure to {FIGURES_DIR / 'gene_rank_transfer.png'}")
