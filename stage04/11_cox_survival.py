"""
Stage 4, Phase 11: Cox proportional-hazards survival analysis.

Fits Cox models to test whether the C1-C6 immune subtype is associated with
overall survival in breast cancer, and whether any association is independent of
the PAM50 molecular subtype. Only primary tumor samples are used (normal-adjacent
tissue is excluded, since it carries no meaningful cancer-survival outcome).
"""

from pathlib import Path

import pandas as pd
from lifelines import CoxPHFitter


PROJECT_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_ROOT / "stage04" / "results"

VALID_SUBTYPES = ["C1", "C2", "C3", "C4", "C5", "C6"]


df = pd.read_csv(RESULTS_DIR / "thorsson_c1c6_labels_brca.csv")

# Primary tumors only (exclude normal-adjacent tissue and any sample without a
# PAM50 tumor subtype).
tumors = df[df["TCGA Subtype"].isin(
    ["BRCA.LumA", "BRCA.LumB", "BRCA.Basal", "BRCA.Her2"]
)].copy()

surv = tumors[tumors["Immune Subtype"].isin(VALID_SUBTYPES)].copy()
surv = surv.dropna(subset=["OS", "OS Time"])
surv["OS Time"] = surv["OS Time"] / 365.25  # days -> years
surv["event"] = surv["OS"].astype(int)

print(f"Tumor samples with survival + C1-C6: {len(surv)}")

# ---------------------------------------------------------------------------
# Model 1: C1-C6 as one-hot covariates (reference = C2).
# ---------------------------------------------------------------------------

dummies = pd.get_dummies(surv["Immune Subtype"], prefix="", prefix_sep="")
dummies = dummies.drop(columns=["C2"])  # C2 becomes the reference level
data1 = pd.concat([
    surv[["OS Time", "event"]].rename(columns={"OS Time": "duration"}),
    dummies,
], axis=1)

cph1 = CoxPHFitter()
cph1.fit(data1, duration_col="duration", event_col="event")
print("\n=== Model 1: C1-C6 (reference C2) ===")
print("Hazard ratio of each subtype relative to C2:")
summary = cph1.summary[["exp(coef)", "p"]].round(3)
print(summary.to_string())

# ---------------------------------------------------------------------------
# Model 2: C2 (immune-hot) + Basal indicator (independence from PAM50).
# ---------------------------------------------------------------------------

data2 = surv.copy()
data2["is_C2"] = (data2["Immune Subtype"] == "C2").astype(int)
data2["is_Basal"] = (data2["TCGA Subtype"] == "BRCA.Basal").astype(int)
data2["duration"] = data2["OS Time"]
data2 = data2[["duration", "event", "is_C2", "is_Basal"]]

cph2 = CoxPHFitter()
cph2.fit(data2, duration_col="duration", event_col="event")
print("\n=== Model 2: C2 + Basal (independence from PAM50) ===")
print(cph2.summary[["exp(coef)", "p"]].round(3).to_string())

hr_c2 = cph2.summary.loc["is_C2", "exp(coef)"]
p_c2 = cph2.summary.loc["is_C2", "p"]
hr_basal = cph2.summary.loc["is_Basal", "exp(coef)"]
p_basal = cph2.summary.loc["is_Basal", "p"]
print(f"\nC2 hazard ratio (adjusted for Basal): {hr_c2:.2f} (p = {p_c2:.3g})")
print(f"Basal hazard ratio (adjusted for C2): {hr_basal:.2f} (p = {p_basal:.3g})")
