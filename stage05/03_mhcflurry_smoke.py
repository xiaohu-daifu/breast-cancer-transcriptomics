"""
Stage 5 (minimal demonstration): MHCflurry binding-prediction smoke test.

Runs MHCflurry's class-I presentation predictor on ~300 synthetic 9-mer peptides
against a handful of common HLA class I alleles, to demonstrate the neoantigen-
prediction pipeline end-to-end without a full HLA-typed cohort run.

This is a committed, minimal demonstration of the tool. The full de-novo
neoantigen run (patient-specific HLA typing + proteome-wide peptide extraction)
was deliberately scoped out; see the stage05 README for the rationale.

Run with the dedicated neoantigen environment (Python 3.12, CPU-only torch):

    .venv-neo/bin/python stage05/03_mhcflurry_smoke.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from mhcflurry import Class1PresentationPredictor


PROJECT_ROOT = Path(__file__).resolve().parent.parent
FIGURES_DIR = PROJECT_ROOT / "stage05" / "figures"
RESULTS_DIR = PROJECT_ROOT / "stage05" / "results"
FIGURES_DIR.mkdir(exist_ok=True)
RESULTS_DIR.mkdir(exist_ok=True)

# Common HLA class I alleles (frequent in European populations).
ALLELES = [
    "HLA-A*02:01",
    "HLA-A*01:01",
    "HLA-A*03:01",
    "HLA-B*07:02",
    "HLA-B*08:01",
    "HLA-C*07:01",
]

# Known HLA-A*02:01 binders used as positive controls.
POSITIVE_CONTROLS = [
    "NLVPMVATV",  # CMV pp65
    "GILGFVFTL",  # influenza M1
    "YLLPAIVHI",  # canonical A*02:01 epitope
]

AA = "ACDEFGHIKLMNPQRSTVWY"
RNG = np.random.default_rng(0)


def random_peptide(length=9):
    return "".join(RNG.choice(list(AA), size=length))


# ~300 random 9-mers, plus the known binders.
peptides = [random_peptide(9) for _ in range(300)]
peptides = peptides + POSITIVE_CONTROLS

# Predict each peptide against each allele.
predictor = Class1PresentationPredictor.load()
rows = []
for allele in ALLELES:
    res = predictor.predict(peptides, alleles=[allele])
    res = res.assign(allele=allele)
    rows.append(res[["peptide", "allele", "affinity", "presentation_score",
                     "presentation_percentile"]])
results = pd.concat(rows, ignore_index=True)

results["is_binder"] = results["affinity"] < 500.0

# ---- Report ----
print(f"Predictions: {len(peptides)} peptides x {len(ALLELES)} alleles "
      f"= {len(results)} peptide-allele pairs\n")

print("Positive controls (HLA-A*02:01; expected strong binders, low nM):")
for pep in POSITIVE_CONTROLS:
    r = results[(results["peptide"] == pep) & (results["allele"] == "HLA-A*02:01")]
    print(f"  {pep:12s} affinity = {r['affinity'].iloc[0]:8.1f} nM "
          f"(percentile {r['presentation_percentile'].iloc[0]:.3f})")

# Distribution over the random peptides (exclude the controls).
random_mask = ~results["peptide"].isin(POSITIVE_CONTROLS)
random_aff = results.loc[random_mask, "affinity"]
print(f"\nRandom 9-mer peptides (n = {random_mask.sum()} peptide-allele pairs):")
print(f"  median affinity   = {random_aff.median():.1f} nM")
print(f"  % binders (<500 nM) = {100 * (random_aff < 500).mean():.1f}%")

# ---- Figure: affinity distribution ----
plt.figure(figsize=(7, 4.5))
plt.hist(np.log10(random_aff.clip(lower=1)), bins=40, color="#1f77b4",
         alpha=0.8, label="random 9-mers")
plt.axvline(np.log10(500), color="r", linestyle="--", label="500 nM binder threshold")
plt.xlabel("log10(affinity, nM)")
plt.ylabel("Count (peptide-allele pairs)")
plt.title("MHCflurry binding affinity of 300 random 9-mer peptides")
plt.legend()
plt.tight_layout()
plt.savefig(FIGURES_DIR / "mhcflurry_smoke.png", dpi=300, bbox_inches="tight")
plt.close()

# ---- Save a compact summary ----
summary = results.groupby("allele").agg(
    n_pairs=("peptide", "size"),
    median_affinity=("affinity", "median"),
    pct_binders=("is_binder", lambda x: 100 * x.mean()),
).round(2)
summary.to_csv(RESULTS_DIR / "mhcflurry_smoke_summary.csv")
print("\nPer-allele summary:")
print(summary.to_string())

print(f"\nSaved figure to {FIGURES_DIR / 'mhcflurry_smoke.png'}")
print(f"Saved summary to {RESULTS_DIR / 'mhcflurry_smoke_summary.csv'}")
