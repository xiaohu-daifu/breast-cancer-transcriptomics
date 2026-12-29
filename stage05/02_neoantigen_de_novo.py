"""
Stage 5 (de novo): compute tumor mutational burden (TMB) from the TCGA-BRCA
mutation MAF (via cBioPortal) and correlate it with the C1-C6 immune subtypes.

This is a de-novo computation from the raw mutation calls, independent of the
published TMB/neoantigen values used in the primary analysis (01_neoantigen.py).
"""

from pathlib import Path

import pandas as pd
import requests
from scipy.stats import kruskal, mannwhitneyu


PROJECT_ROOT = Path(__file__).resolve().parent.parent
LABELS_PATH = PROJECT_ROOT / "stage04" / "results" / "thorsson_c1c6_labels_brca.csv"
OUT_DIR = PROJECT_ROOT / "stage05" / "results"

CBIO = "https://www.cbioportal.org/api"
PROFILE = "brca_tcga_pan_can_atlas_2018_mutations"
SAMPLE_LIST = "brca_tcga_pan_can_atlas_2018_sequenced"
EXOME_MB = 30.0  # approximate WES exome size in megabases

SUBTYPES = ["C1", "C2", "C3", "C4", "C5", "C6"]



# 1. Fetch the MAF


url = f"{CBIO}/molecular-profiles/{PROFILE}/mutations/fetch"
r = requests.post(
    url,
    params={"projection": "DETAILED"},
    json={"sampleListId": SAMPLE_LIST},
    timeout=300,
)
r.raise_for_status()
mut = pd.DataFrame(r.json())
print(f"Mutations fetched: {len(mut)}")

# The PanCanAtlas MAF is already restricted to nonsilent variants.
nonsilent = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del",
    "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Splice_Site",
    "Translation_Start_Site", "Nonstop_Mutation", "Splice_Region",
}
mut = mut[mut["mutationType"].isin(nonsilent)]
print(f"Nonsilent mutations: {len(mut)}")

# 2. TMB per sample

tmb = mut.groupby("sampleId").size() / EXOME_MB
tmb = tmb.rename("TMB_de_novo").reset_index()
tmb["patient"] = tmb["sampleId"].str[:12]

labels = pd.read_csv(LABELS_PATH)
labels = labels[['TCGA Participant Barcode', 'Immune Subtype', 'TCGA Subtype']].rename(
    columns={'TCGA Participant Barcode': 'patient'}
)
# Primary tumors only (exclude normal-adjacent tissue).
labels = labels[labels['TCGA Subtype'].isin(
    ['BRCA.LumA', 'BRCA.LumB', 'BRCA.Basal', 'BRCA.Her2']
)]

merged = tmb.merge(labels, on="patient")
merged = merged[merged["Immune Subtype"].isin(SUBTYPES)]

print(f"Samples with TMB + subtype: {len(merged)}")

present = sorted(merged["Immune Subtype"].unique())

# 3. Statistical tests

groups = [
    merged.loc[merged["Immune Subtype"] == s, "TMB_de_novo"].dropna() for s in present
]
h, p = kruskal(*groups)
print(f"\nKruskal-Wallis (de-novo TMB): H = {h:.1f}, p = {p:.2e}")

c2 = merged[merged["Immune Subtype"] == "C2"]["TMB_de_novo"]
print("\nC2 vs others (de-novo TMB, Mann-Whitney):")
for s in present:
    if s == "C2":
        continue
    other = merged[merged["Immune Subtype"] == s]["TMB_de_novo"]
    _, pw = mannwhitneyu(c2, other, alternative="two-sided")
    print(f"  C2 ({c2.median():.1f}) vs {s} ({other.median():.1f}): p = {pw:.2e}")

print("\nMedian de-novo TMB by subtype:")
print(merged.groupby("Immune Subtype")["TMB_de_novo"].median().round(2).to_string())

# 4. Save

out = OUT_DIR / "tcga_brca_tmb_de_novo.csv"
merged.to_csv(out, index=False)
print(f"\nSaved to {out}")
