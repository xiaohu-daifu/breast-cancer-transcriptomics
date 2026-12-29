"""
Stage 4, Phase 9: Visualize the official-classifier transfer result.

Compares the TCGA-BRCA ground-truth C1-C6 distribution against the official
ImmuneSubtypeClassifier assignment on METABRIC. The classifier reproduces TCGA
(100% self-check) but collapses to C4 on the microarray platform.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_ROOT / "stage04" / "results"
FIGURES_DIR = PROJECT_ROOT / "stage04" / "figures"
FIGURES_DIR.mkdir(exist_ok=True)

SUBTYPE_ORDER = ["C1", "C2", "C3", "C4", "C5", "C6"]

# TCGA-BRCA ground truth (primary tumors only).
labels = pd.read_csv(RESULTS_DIR / "thorsson_c1c6_labels_brca.csv")
labels = labels[labels["TCGA Subtype"].isin(
    ["BRCA.LumA", "BRCA.LumB", "BRCA.Basal", "BRCA.Her2"]
)]
tcga_dist = labels["Immune Subtype"].value_counts(normalize=True).reindex(
    SUBTYPE_ORDER, fill_value=0.0
)

# Official classifier on METABRIC.
cls = pd.read_csv(RESULTS_DIR / "metabric_c1c6_classifier.csv")
meta_dist = (
    cls["BestCall"].apply(lambda x: f"C{int(x)}").value_counts(normalize=True)
    .reindex(SUBTYPE_ORDER, fill_value=0.0)
)

comp = pd.DataFrame({"TCGA-BRCA (ground truth)": tcga_dist,
                     "METABRIC (official classifier)": meta_dist})

ax = comp.plot(kind="bar", figsize=(8, 5), color=["#1f77b4", "#ff7f0e"],
               rot=0, width=0.7)
ax.set_ylabel("Fraction of samples")
ax.set_xlabel("Immune subtype")
ax.set_title("C1-C6 transfer: TCGA ground truth vs METABRIC (official classifier)")
ax.legend(loc="upper right")
for p in ax.patches:
    ax.annotate(f"{p.get_height():.2f}", (p.get_x() + p.get_width() / 2,
                p.get_height()), ha="center", va="bottom", fontsize=8)

plt.tight_layout()
plt.savefig(FIGURES_DIR / "metabric_c1c6_classifier.png", dpi=300,
            bbox_inches="tight")
plt.close()

print("TCGA-BRCA ground truth distribution:")
print(tcga_dist.round(3).to_string())
print("\nMETABRIC (official classifier) distribution:")
print(meta_dist.round(3).to_string())
print(f"\nSaved figure to {FIGURES_DIR / 'metabric_c1c6_classifier.png'}")
