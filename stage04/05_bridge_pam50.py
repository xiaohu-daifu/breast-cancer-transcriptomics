"""
Stage 5: Bridge PAM50 (molecular) <-> C1-C6 (immune) subtypes in BRCA.

Maps how the molecular subtypes (PAM50) distribute across the immune subtypes
(C1-C6), with a chi-square test and enrichment heatmap.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import chi2_contingency


PROJECT_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_ROOT / "stage04" / "results"
FIGURES_DIR = PROJECT_ROOT / "stage04" / "figures"
FIGURES_DIR.mkdir(exist_ok=True)

PAM50_MAP = {
    "BRCA.Basal": "Basal",
    "BRCA.Her2": "HER2",
    "BRCA.LumA": "Luminal A",
    "BRCA.LumB": "Luminal B",
    "BRCA.Normal": "Normal",
}
PAM50_ORDER = ["Basal", "HER2", "Luminal A", "Luminal B", "Normal"]
SUBTYPE_ORDER = ["C1", "C2", "C3", "C4", "C6"]
SUBTYPE_COLORS = {
    "C1": "#1f77b4",
    "C2": "#ff7f0e",
    "C3": "#2ca02c",
    "C4": "#d62728",
    "C6": "#8c564b",
}


def save(name):
    plt.tight_layout()
    plt.savefig(FIGURES_DIR / name, dpi=300, bbox_inches="tight")
    plt.close()


df = pd.read_csv(RESULTS_DIR / "thorsson_c1c6_labels_brca.csv")
df["PAM50"] = df["TCGA Subtype"].map(PAM50_MAP)

valid = df[
    df["Immune Subtype"].isin(SUBTYPE_ORDER) & df["PAM50"].isin(PAM50_ORDER)
].copy()

ct = pd.crosstab(valid["PAM50"], valid["Immune Subtype"]).reindex(
    index=PAM50_ORDER, columns=SUBTYPE_ORDER
)

print("=== PAM50 x C1-C6 crosstab ===\n")
print(ct.to_string())
print()

# Chi-square test of independence.
chi2, p, dof, expected = chi2_contingency(ct)
print(f"Chi-square test: chi2 = {chi2:.1f}, p = {p:.2e}, dof = {dof}\n")

# Figure 1: stacked bar (fraction of C1-C6 within each PAM50 subtype)
frac = ct.div(ct.sum(axis=1), axis=0)

plt.figure(figsize=(9, 6))
bottom = np.zeros(len(PAM50_ORDER))
for subtype in SUBTYPE_ORDER:
    plt.bar(PAM50_ORDER, frac[subtype], bottom=bottom,
            label=subtype, color=SUBTYPE_COLORS[subtype])
    bottom += frac[subtype].values
plt.ylabel("Fraction")
plt.title("Immune subtype (C1-C6) composition within each PAM50 subtype (BRCA)")
plt.legend(title="Immune subtype", bbox_to_anchor=(1.01, 1), loc="upper left")
save("pam50_c1c6_stacked.png")

# Figure 2: enrichment heatmap (log2 observed/expected)
exp = pd.DataFrame(
    np.outer(ct.sum(axis=1), ct.sum(axis=0)) / ct.sum().sum(),
    index=ct.index,
    columns=ct.columns,
)
enrich = np.log2((ct + 1e-9) / (exp + 1e-9))

plt.figure(figsize=(7, 5))
sns.heatmap(enrich, cmap="RdBu_r", center=0, annot=True, fmt=".1f",
            linewidths=0.5, cbar_kws={"label": "log2(observed / expected)"})
plt.title("Immune subtype enrichment within PAM50 subtype (BRCA)")
plt.xlabel("Immune subtype")
plt.ylabel("PAM50 subtype")
save("pam50_c1c6_enrichment.png")

print("Saved figures to", FIGURES_DIR)
