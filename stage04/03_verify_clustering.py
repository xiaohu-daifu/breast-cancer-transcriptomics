"""
Verify that the C1-C6 immune-subtype structure is recoverable from the five
published determinants by re-clustering and measuring concordance (adjusted
Rand index) against the published labels.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from sklearn.preprocessing import StandardScaler


PROJECT_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_ROOT / "stage04" / "results"

DETERMINANTS = [
    "Wound Healing",
    "Macrophage Regulation",
    "Lymphocyte Infiltration Signature Score",
    "IFN-gamma Response",
    "TGF-beta Response",
]

VALID_SUBTYPES = ["C1", "C2", "C3", "C4", "C5", "C6"]


df = pd.read_csv(RESULTS_DIR / "thorsson_c1c6_labels_brca.csv")

# Keep samples with a valid subtype label and complete determinant values.
valid = df[df["Immune Subtype"].isin(VALID_SUBTYPES)].copy()
valid = valid.dropna(subset=DETERMINANTS)

print(f"BRCA samples with valid subtype + complete determinants: {len(valid)}")

X = valid[DETERMINANTS].to_numpy()
labels = valid["Immune Subtype"].to_numpy()

# Standardize the determinants (clustering is scale-sensitive).
X = StandardScaler().fit_transform(X)

# Hierarchical clustering (Ward), cut into 6 clusters.
Z = linkage(X, method="ward")
hc = fcluster(Z, t=6, criterion="maxclust")

# K-means, 6 clusters.
km = KMeans(n_clusters=6, random_state=0, n_init=10).fit_predict(X)

ari_hc = adjusted_rand_score(labels, hc)
ari_km = adjusted_rand_score(labels, km)

print("\nAdjusted Rand Index vs published C1-C6:")
print(f"  Hierarchical (Ward): {ari_hc:.3f}")
print(f"  K-means:             {ari_km:.3f}")

print("\nPublished C1-C6 x hierarchical-cluster crosstab:")
print(pd.crosstab(valid["Immune Subtype"], hc))
