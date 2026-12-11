"""
Stage 6: Transfer C1-C6 immune subtypes to METABRIC via nearest-centroid.

Builds per-subtype expression centroids from TCGA-BRCA, assigns each METABRIC
sample to the nearest centroid (Pearson correlation), then validates: survival,
PAM50 mapping, and distribution comparison.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test


PROJECT_ROOT = Path(__file__).resolve().parent.parent

DATA_DIR = PROJECT_ROOT / "data"
RESULTS_DIR = PROJECT_ROOT / "stage04" / "results"
FIGURES_DIR = PROJECT_ROOT / "stage04" / "figures"
FIGURES_DIR.mkdir(exist_ok=True)

SUBTYPE_ORDER = ["C1", "C2", "C3", "C4", "C5", "C6"]
SUBTYPE_COLORS = {
    "C1": "#1f77b4", "C2": "#ff7f0e", "C3": "#2ca02c",
    "C4": "#d62728", "C5": "#9467bd", "C6": "#8c564b",
}


def save(name):
    plt.tight_layout()
    plt.savefig(FIGURES_DIR / name, dpi=300, bbox_inches="tight")
    plt.close()


# ---------------------------------------------------------------------------
# 1. Build TCGA centroids
# ---------------------------------------------------------------------------

tcga = pd.read_csv(DATA_DIR / "tcga_brca" / "expression.csv.gz", index_col=0)
tcga = np.log2(tcga + 1)
tcga.columns = [c.rsplit("-", 1)[0] for c in tcga.columns]  # sample -> patient

labels = pd.read_csv(RESULTS_DIR / "thorsson_c1c6_labels_brca.csv")
labels = labels[labels["Immune Subtype"].isin(SUBTYPE_ORDER)]
barcode_to_subtype = dict(
    zip(labels["TCGA Participant Barcode"], labels["Immune Subtype"])
)

samples = [c for c in tcga.columns if c in barcode_to_subtype]
print(f"TCGA samples with a subtype label: {len(samples)}")

centroids = {}
for subtype in SUBTYPE_ORDER:
    cols = [s for s in samples if barcode_to_subtype[s] == subtype]
    if cols:
        centroids[subtype] = tcga.loc[:, cols].mean(axis=1)

centroid_df = pd.DataFrame(centroids)

# ---------------------------------------------------------------------------
# 2. Load METABRIC + common genes
# ---------------------------------------------------------------------------

metabric = pd.read_csv(DATA_DIR / "metabric" / "expression.csv.gz", index_col=0)
if metabric.median().median() > 50:
    metabric = np.log2(metabric + 1)

common = tcga.index.intersection(metabric.index)
metabric = metabric.loc[common]
metabric = metabric.dropna(axis=0)  # drop genes with any NaN

common_clean = metabric.index
print(f"Common genes after NaN removal: {len(common_clean)}")

X = metabric.T  # samples x genes
C = centroid_df.loc[common_clean].T  # subtypes x genes

# Center + normalize -> Pearson correlation via cosine similarity.
Xc = X.sub(X.mean(axis=1), axis=0)
Cc = C.sub(C.mean(axis=1), axis=0)
Xn = Xc.div(np.linalg.norm(Xc, axis=1), axis=0)
Cn = Cc.div(np.linalg.norm(Cc, axis=1), axis=0)
corr = Xn @ Cn.T  # METABRIC samples x subtypes

assigned = corr.idxmax(axis=1)
print("\nMETABRIC C1-C6 assignment distribution:")
print(assigned.value_counts().reindex(SUBTYPE_ORDER).to_string())

# Save assignments.
assign_df = assigned.rename("Immune Subtype").reset_index()
assign_df.columns = ["sample_id", "Immune Subtype"]
assign_df.to_csv(RESULTS_DIR / "metabric_c1c6_assignment.csv", index=False)
print(f"\nSaved assignments to {RESULTS_DIR / 'metabric_c1c6_assignment.csv'}")

# ---------------------------------------------------------------------------
# 3. Validate: survival
# ---------------------------------------------------------------------------

clinical = pd.read_csv(DATA_DIR / "metabric" / "clinical_patient.csv")

# Find the patient/sample ID column.
id_col = "patientId" if "patientId" in clinical.columns else clinical.columns[0]

clinical["event"] = clinical["OS_STATUS"].map(
    lambda x: 1 if str(x).startswith("1") else 0
)
surv = clinical[[id_col, "OS_MONTHS", "event"]].dropna().copy()
surv = surv.merge(assign_df, left_on=id_col, right_on="sample_id")

surv = surv[surv["Immune Subtype"].isin(SUBTYPE_ORDER)]

p = multivariate_logrank_test(
    surv["OS_MONTHS"], surv["Immune Subtype"], surv["event"]
).p_value
print(f"\nMETABRIC multivariate log-rank p-value: {p:.3g}")

kmf = KaplanMeierFitter()
plt.figure(figsize=(8, 6))
for s in [s for s in SUBTYPE_ORDER if s in surv["Immune Subtype"].unique()]:
    m = surv["Immune Subtype"] == s
    kmf.fit(surv.loc[m, "OS_MONTHS"], surv.loc[m, "event"], label=s)
    kmf.plot_survival_function(color=SUBTYPE_COLORS[s])
plt.xlabel("Time (months)")
plt.ylabel("Overall survival probability")
plt.title("Overall survival by transferred C1-C6 subtype (METABRIC)")
plt.legend(title="Subtype")
save("metabric_c1c6_survival.png")

# ---------------------------------------------------------------------------
# 4. Validate: PAM50 mapping + distribution
# ---------------------------------------------------------------------------

pam = clinical[[id_col, "CLAUDIN_SUBTYPE"]].merge(
    assign_df, left_on=id_col, right_on="sample_id"
)
pam = pam[pam["CLAUDIN_SUBTYPE"].notna()]

ct = pd.crosstab(pam["CLAUDIN_SUBTYPE"], pam["Immune Subtype"]).reindex(
    columns=SUBTYPE_ORDER
)
print("\nMETABRIC PAM50 x transferred C1-C6 crosstab:")
print(ct.to_string())

# Distribution comparison (TCGA vs METABRIC).
tcga_dist = labels["Immune Subtype"].value_counts(normalize=True)
meta_dist = assigned.value_counts(normalize=True)
comp = pd.DataFrame({"TCGA": tcga_dist, "METABRIC": meta_dist}).reindex(SUBTYPE_ORDER)

plt.figure(figsize=(7, 5))
comp.plot(kind="bar", color=["#1f77b4", "#ff7f0e"])
plt.ylabel("Fraction")
plt.title("C1-C6 distribution: TCGA vs transferred METABRIC")
plt.xlabel("Immune subtype")
plt.xticks(rotation=0)
save("metabric_c1c6_distribution.png")

print("\nSaved validation figures to", FIGURES_DIR)
