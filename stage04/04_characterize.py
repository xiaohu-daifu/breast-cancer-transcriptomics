"""
Characterize the C1-C6 immune subtypes in breast cancer (BRCA):
- distribution
- Kaplan-Meier overall survival
- CIBERSORT immune-cell composition (heatmap)
- TMB / aneuploidy / neoantigen (box plots)
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from lifelines import KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test


PROJECT_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_ROOT / "stage04" / "results"
FIGURES_DIR = PROJECT_ROOT / "stage04" / "figures"
FIGURES_DIR.mkdir(exist_ok=True)

SUBTYPE_ORDER = ["C1", "C2", "C3", "C4", "C5", "C6"]
SUBTYPE_COLORS = {
    "C1": "#1f77b4",
    "C2": "#ff7f0e",
    "C3": "#2ca02c",
    "C4": "#d62728",
    "C5": "#9467bd",
    "C6": "#8c564b",
}

CIBERSORT = [
    "B Cells Memory", "B Cells Naive",
    "Dendritic Cells Activated", "Dendritic Cells Resting",
    "Eosinophils", "Macrophages M0", "Macrophages M1", "Macrophages M2",
    "Mast Cells Activated", "Mast Cells Resting", "Monocytes", "Neutrophils",
    "NK Cells Activated", "NK Cells Resting", "Plasma Cells",
    "T Cells CD4 Memory Activated", "T Cells CD4 Memory Resting",
    "T Cells CD4 Naive", "T Cells CD8", "T Cells Follicular Helper",
    "T Cells gamma delta", "T Cells Regulatory Tregs",
]


def save(name):
    plt.tight_layout()
    plt.savefig(FIGURES_DIR / name, dpi=300, bbox_inches="tight")
    plt.close()


df = pd.read_csv(RESULTS_DIR / "thorsson_c1c6_labels_brca.csv")
# Primary tumors only: exclude normal-adjacent tissue (BRCA.Normal), which has
# no meaningful cancer survival outcome and ~0 mutations / aneuploidy.
df = df[df["TCGA Subtype"].isin(
    ["BRCA.LumA", "BRCA.LumB", "BRCA.Basal", "BRCA.Her2"]
)]
valid = df[df["Immune Subtype"].isin(SUBTYPE_ORDER)].copy()

# ---------------------------------------------------------------------------
# 1. Distribution
# ---------------------------------------------------------------------------

counts = valid["Immune Subtype"].value_counts().reindex(
    [s for s in SUBTYPE_ORDER if s in valid["Immune Subtype"].unique()]
)

plt.figure(figsize=(7, 5))
plt.bar(counts.index, counts.values, color=[SUBTYPE_COLORS[s] for s in counts.index])
plt.xlabel("Immune subtype")
plt.ylabel("Number of samples")
plt.title("C1-C6 immune subtype distribution (TCGA-BRCA)")
for i, v in enumerate(counts.values):
    plt.text(i, v, str(v), ha="center", va="bottom")
save("c1c6_distribution.png")

# ---------------------------------------------------------------------------
# 2. Kaplan-Meier overall survival
# ---------------------------------------------------------------------------

surv = valid[["Immune Subtype", "OS", "OS Time"]].dropna().copy()
surv["OS Time"] = surv["OS Time"] / 365.25  # days -> years

kmf = KaplanMeierFitter()
plt.figure(figsize=(8, 6))

groups = {}
for subtype in [s for s in SUBTYPE_ORDER if s in surv["Immune Subtype"].unique()]:
    mask = surv["Immune Subtype"] == subtype
    kmf.fit(surv.loc[mask, "OS Time"], surv.loc[mask, "OS"], label=subtype)
    kmf.plot_survival_function(color=SUBTYPE_COLORS[subtype])
    groups[subtype] = (surv.loc[mask, "OS Time"], surv.loc[mask, "OS"])

plt.xlabel("Time (years)")
plt.ylabel("Overall survival probability")
plt.title("Overall survival by C1-C6 immune subtype (BRCA)")
plt.legend(title="Subtype")

# Multivariate log-rank test across all present subtypes.
p = multivariate_logrank_test(
    surv["OS Time"], surv["Immune Subtype"], surv["OS"]
).p_value
print(f"Multivariate log-rank p-value (all subtypes): {p:.3g}")

save("c1c6_survival.png")

# ---------------------------------------------------------------------------
# 3. CIBERSORT immune-cell composition (heatmap)
# ---------------------------------------------------------------------------

comp = valid.groupby("Immune Subtype")[CIBERSORT].mean().reindex(
    [s for s in SUBTYPE_ORDER if s in valid["Immune Subtype"].unique()]
)

plt.figure(figsize=(12, 5))
sns.heatmap(comp, cmap="YlOrRd", annot=True, fmt=".2f",
            linewidths=0.5, cbar_kws={"label": "Mean CIBERSORT fraction"})
plt.title("CIBERSORT immune-cell composition by C1-C6 subtype (BRCA)")
plt.xlabel("Cell type")
plt.ylabel("Immune subtype")
save("c1c6_cibersort.png")

# ---------------------------------------------------------------------------
# 4. TMB / aneuploidy / neoantigen
# ---------------------------------------------------------------------------

metrics = {
    "Nonsilent Mutation Rate": "TMB (nonsilent mut/Mb)",
    "Aneuploidy Score": "Aneuploidy score",
    "SNV Neoantigens": "SNV neoantigen count",
}

fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))

for ax, (col, title) in zip(axes, metrics.items()):
    plot = valid[["Immune Subtype", col]].dropna()
    order = [s for s in SUBTYPE_ORDER if s in plot["Immune Subtype"].unique()]
    sns.boxplot(data=plot, x="Immune Subtype", y=col, order=order,
                hue="Immune Subtype", palette=[SUBTYPE_COLORS[s] for s in order],
                legend=False, ax=ax)
    ax.set_title(title)
    ax.set_xlabel("Immune subtype")
    ax.set_ylabel("")

plt.suptitle("Genomic burden by C1-C6 immune subtype (BRCA)", y=1.02)
save("c1c6_tmb_aneuploidy.png")

print("Saved figures to", FIGURES_DIR)
