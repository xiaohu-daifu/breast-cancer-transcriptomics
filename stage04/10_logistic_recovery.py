"""
Stage 4, Phase 10: Supervised recovery of C1-C6 from the five determinants.

Trains a multinomial logistic regression to recover the published immune subtype
from the five Thorsson determinants, with stratified cross-validation, to
quantify how well the determinants encode the subtype signal (reported ~87%
accuracy). This is the reproducible counterpart to the ad-hoc result cited in
the README and manuscript.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import classification_report, confusion_matrix
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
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
valid = df[df["Immune Subtype"].isin(VALID_SUBTYPES)].copy()
valid = valid.dropna(subset=DETERMINANTS)
print(f"BRCA samples with valid subtype + complete determinants: {len(valid)}")

X = valid[DETERMINANTS].to_numpy()
y = valid["Immune Subtype"].to_numpy()

# Standardized features + multinomial logistic regression (one-vs-rest is the
# default and is what underlies the 6-class recovery).
clf = make_pipeline(
    StandardScaler(),
    LogisticRegression(max_iter=2000, solver="lbfgs"),
)

# Stratified 5-fold cross-validated predictions (out-of-fold, no leakage).
cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=0)
y_pred = cross_val_predict(clf, X, y, cv=cv, method="predict")

acc = (y_pred == y).mean()
print(f"\nStratified 5-fold cross-validated accuracy: {acc:.3f} "
      f"({acc * 100:.1f}%)")

print("\nPer-subtype classification report:")
print(classification_report(y, y_pred, digits=3))

print("Confusion matrix (rows = true, cols = predicted):")
print(pd.DataFrame(
    confusion_matrix(y, y_pred, labels=VALID_SUBTYPES),
    index=VALID_SUBTYPES, columns=VALID_SUBTYPES,
))
