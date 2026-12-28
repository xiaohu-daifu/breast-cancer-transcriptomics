"""
Stage 3 (re-run): over-representation analysis using the custom 14,056-gene
background (the detected genes) instead of Enrichr's own universe.

Uses gseapy.enrich() with local gene-set dictionaries (downloaded via
get_library) and the experiment-specific background.
"""

from pathlib import Path
import json

import gseapy
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_ROOT / "stage03" / "results"

LIBRARIES = {
    "MSigDB_Hallmark_2020": "Hallmark",
    "KEGG_2021_Human": "KEGG",
    "GO_Biological_Process_2021": "GO_BP",
}

CONTRASTS = [
    "Basal_vs_LuminalA",
    "Basal_vs_LuminalB",
    "Basal_vs_HER2",
    "LuminalB_vs_LuminalA",
    "HER2_vs_LuminalA",
    "HER2_vs_LuminalB",
]


with open(RESULTS_DIR / "gene_lists.json") as f:
    gene_lists = json.load(f)

background = gene_lists["background"]

# Download gene-set libraries as local dicts.
libraries = {}
for name, short in LIBRARIES.items():
    libraries[name] = gseapy.get_library(name, organism="human")
    print(f"Downloaded {name}: {len(libraries[name])} terms")

# Run ORA with the custom background.
ora_rows = []

for contrast in CONTRASTS:
    for direction in ["up", "down"]:
        genes = gene_lists[f"{contrast}_{direction}"]
        for name, short in LIBRARIES.items():
            res = gseapy.enrich(
                gene_list=genes,
                gene_sets=libraries[name],
                background=background,
                outdir=None,
                no_plot=True,
            )
            df = res.results.copy()
            df["Contrast"] = contrast
            df["Direction"] = direction
            df["Library"] = short
            ora_rows.append(df)
            print(f"  {contrast} {direction} {short}: {len(df)} terms")


ora = pd.concat(ora_rows, ignore_index=True)
out = RESULTS_DIR / "ora_custom_background.csv"
ora.to_csv(out, index=False)
print(f"\nSaved {len(ora)} rows to {out}")
