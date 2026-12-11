"""
Extract the C1-C6 immune-subtype labels and determinants from the Thorsson
2018 supplementary (mmc2.xlsx) into clean CSVs.

Input:
    stage04/Thorsson_mmc2.xlsx  (downloaded from ars.els-cdn.com; see README)

Outputs:
    stage04/results/thorsson_c1c6_labels.csv        full pan-cancer (11,080)
    stage04/results/thorsson_c1c6_labels_brca.csv   BRCA subset (1,087)
"""

from pathlib import Path

import openpyxl
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parent.parent

STAGE04 = PROJECT_ROOT / "stage04"
RESULTS_DIR = STAGE04 / "results"
RESULTS_DIR.mkdir(exist_ok=True)

MMC2_PATH = STAGE04 / "Thorsson_mmc2.xlsx"


wb = openpyxl.load_workbook(MMC2_PATH, read_only=True)
ws = wb["PanImmune_MS"]

rows = list(ws.iter_rows(values_only=True))
header = rows[0]
data = rows[1:]

df = pd.DataFrame(data, columns=header)

# Full pan-cancer table.
full_path = RESULTS_DIR / "thorsson_c1c6_labels.csv"
df.to_csv(full_path, index=False)
print(f"Full pan-cancer: {df.shape} -> {full_path}")

# BRCA subset (the analysis cohort).
brca = df[df["TCGA Study"] == "BRCA"].copy()
brca_path = RESULTS_DIR / "thorsson_c1c6_labels_brca.csv"
brca.to_csv(brca_path, index=False)
print(f"BRCA subset: {brca.shape} -> {brca_path}")

print("\nBRCA Immune Subtype distribution:")
print(brca["Immune Subtype"].value_counts(dropna=False))
