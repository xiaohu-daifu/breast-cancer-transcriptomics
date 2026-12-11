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


df = pd.read_csv(RESULTS_DIR / "thorsson_c1c6_labels_brca.csv")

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
    print(f"{label}: H = {h:.1f}, p = {p:.2e}")

# ---------------------------------------------------------------------------
# Pairwise Mann-Whitney U: C2 vs each other subtype
# ---------------------------------------------------------------------------

print("\n=== Pairwise Mann-Whitney U: C2 vs others ===\n")

c2 = valid[valid["Immune Subtype"] == "C2"]

for col, label in METRICS.items():
    c2_vals = c2[col].dropna()
    print(f"{label}:")
    for s in present:
        if s == "C2":
            continue
        other = valid.loc[valid["Immune Subtype"] == s, col].dropna()
        u, p = mannwhitneyu(c2_vals, other, alternative="two-sided")
        direction = "higher" if c2_vals.median() > other.median() else "lower"
        print(f"  C2 vs {s}: C2 median {c2_vals.median():.1f} vs {other.median():.1f} ({direction}); p = {p:.2e}")
    print()

# ---------------------------------------------------------------------------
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
