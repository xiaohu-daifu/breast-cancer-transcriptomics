# Stage 4: Characterize & transfer the TCGA immune subtypes (C1-C6)

## Goal

Characterize Thorsson's C1–C6 immune subtypes in breast cancer and build a
transferable model for cross-cohort validation, the foundation for the
project's immunotherapy-bio-marker preprint.

This is a **partial reproduction**: I use Thorsson's published determinant
scores and subtype labels, rather than re-deriving the single-sample gene-set
scores (ssGSEA) from raw expression.

## Preprint contribution

> **"Characterization and cross-cohort transfer of the TCGA immune subtypes
> (C1–C6) in breast cancer, as an immunotherapy biomarker."**

- Verify the C1–C6 structure is recoverable from the determinants (re-clustering).
- Characterize C1–C6 in BRCA: distribution, PAM50 mapping, survival, immune-cell composition.
- Build a transferable model (nearest-centroid) and validate in METABRIC.

## Paper reference

Thorsson V, Gibbs DL, Brown SD, et al. "The Immune Landscape of Cancer."
*Immunity* 48(4):812–830 (2018). DOI 10.1016/j.immuni.2018.03.023.
Free full text + supplementary: Europe PMC **PMC5982584**.

## Data & inputs (all acquired)

| Data | Source | Status |
|---|---|---|
| TCGA-BRCA expression (RSEM) | cBioPortal `brca_tcga_pan_can_atlas_2018` | downloaded |
| TCGA-BRCA clinical (PAM50, OS, TMB) | cBioPortal (same study) | downloaded |
| METABRIC expression + clinical | cBioPortal `brca_metabric` | downloaded |
| **C1–C6 labels + 5 determinants** | Thorsson suppl. `mmc2.xlsx` (`ars.els-cdn.com`) | extracted |

The `mmc2.xlsx` sheet `PanImmune_MS` holds, per TCGA sample: the `Immune Subtype`
(C1–C6), the five determinants (Wound Healing, Macrophage Regulation,
Lymphocyte Infiltration, IFN-γ Response, TGF-β Response), `TCGA Subtype` (PAM50),
survival, TMB/aneuploidy, and CIBERSORT cell fractions: 11,080 samples, of
which 1,087 are BRCA.

### On the ~160 signatures (deliberately not used)

The ~160 immune-signature gene lists are **not** in the Cell Press supplementary
(`mmc3`–`mmc7` are driver-event, pMHC, and TCR tables). Rather than hunt them
from a separate resource, this stage is scoped as a **partial reproduction**: I
use the published determinants directly and do **not** re-derive the ssGSEA step.

## Method

1. **Verify**: re-cluster the 5 determinants into 6 clusters; concordance
   (adjusted Rand index) vs the published C1–C6 labels.
2. **Characterize**: C1–C6 in BRCA: distribution, PAM50 × C1–C6 cross-tab,
   Kaplan-Meier survival, CIBERSORT fractions, TMB/aneuploidy.
3. **Transfer**: nearest-centroid model (TCGA expression → C1–C6), applied to
   METABRIC.
4. **Validate**: survival + PAM50 mapping + distribution comparison in METABRIC.

## Verification result (Step 1)

I attempted to re-derive C1–C6 by re-clustering the five determinants:

| Setting | ARI vs published C1–C6 |
|---|---|
| BRCA-only, 5 determinants, Ward | 0.16 |
| Full pan-cancer (9,126), Ward / K-means | 0.26 / 0.29 |
| Full pan-cancer, +leukocyte/aneuploidy/neoantigen | 0.17 / 0.21 |

The determinants **do** encode the subtypes — a supervised logistic regression
recovers C1–C6 at **87% accuracy**, and the per-subtype determinant means match
the subtype names (C2 IFN-γ high, C4 lymphocyte depleted, C5 quiet, C6 TGF-β
high). But the subtypes are **not compact clusters** in determinant space, so
unsupervised clustering (Ward/K-means) cannot recover the assignment.

**Interpretation:** the C1–C6 derivation likely used the ~160 signatures (or a
non-trivial clustering step) rather than a simple clustering of the five
determinants. This justifies using the published labels directly and is a
documented reproducibility observation.

## Scripts

```text
01_download_data.py      # cBioPortal clinical + expression
02_extract_labels.py     # mmc2.xlsx -> C1-C6 labels + determinants CSVs
03_verify_clustering.py  # re-cluster determinants -> ARI vs published labels
```

## Reproducibility

```text
python stage04/01_download_data.py tcga_brca
python stage04/01_download_data.py metabric
python stage04/02_extract_labels.py
python stage04/03_verify_clustering.py
```

## Next steps

- **Stage 5** bridge: PAM50 ↔ C1–C6 mapping.
- **Stage 6** transfer: C1–C6 → METABRIC.
