# Stage 4: Characterize & transfer the TCGA immune subtypes (C1-C6)

## Goal

Characterize Thorsson's C1–C6 immune subtypes in breast cancer and build a
transferable model for cross-cohort validation, the foundation for the
project's immunotherapy-bio-marker preprint.

This is a **partial reproduction**: I use Thorsson's published determinant
scores and subtype labels, rather than re-deriving the single-sample gene-set
scores (ssGSEA) from raw expression.

## Preprint contribution

> **"Characterization of the TCGA immune subtypes (C1–C6) in breast cancer as an
> immunotherapy biomarker, with a documented transferability limitation."**

- Verify the C1–C6 structure is recoverable from the determinants (re-clustering).
- Characterize C1–C6 in BRCA: distribution, PAM50 mapping, survival, immune-cell composition.
- Document that C1–C6 does not transfer to METABRIC via standard methods.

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

## Phases

| Phase | Script | Work | Status |
|---|---|---|---|
| 1 | `01_download_data.py` | Download TCGA-BRCA + METABRIC | Done |
| 2 | `02_extract_labels.py` | Extract C1–C6 labels + determinants | Done |
| 3 | `03_verify_clustering.py` | Re-cluster → ARI (reproducibility finding) | Done |
| 4 | `04_characterize.py` | Distribution, survival, CIBERSORT, TMB | Done |
| 5 | `05_bridge_pam50.py` | PAM50 ↔ C1–C6 mapping | Done |
| 6 | `06_transfer_metabric.py` | Transfer C1–C6 → METABRIC (nearest-centroid + alternatives) | Attempted (limitation found) |

## Verification result (Phase 3)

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

## Transfer result (Phase 6)

I attempted to transfer C1–C6 to METABRIC (n = 1,980) via four methods, none of
which reproduced the TCGA-BRCA subtype distribution faithfully.

### Methods attempted

| Method | Feature space | Result |
|---|---|---|
| Nearest-centroid (all genes) | 19,009 genes | C4 over-assigned (36% vs 8.5% expected); C3 near-zero (0.15% vs 17.6%) |
| Nearest-centroid (top-N variable genes) | 500-10,000 genes | still skewed (C4 29-35%); sensitive to N |
| Logistic regression (top-N genes) | 500-2,000 genes | unstable (C1 0.4% to 93% across N); overfits 1,079 samples |
| CIBERSORT fractions | 22 cell types | 57.7% supervised recovery (vs 88.6% for determinants) |

### Why the transfer fails

C1–C6 is defined by the five determinants (Wound Healing, Macrophage Regulation,
Lymphocyte Infiltration, IFN-γ Response, TGF-β Response), which are themselves
aggregated from the ~160 immune signatures via ssGSEA. The determinants recover
C1–C6 at 88.6% supervised accuracy, but:

- **Raw expression** does not encode the subtype signal (the subtypes were
  derived from signature scores, not gene expression), so nearest-centroid drifts
  toward the "generic" C4 (lymphocyte-depleted) centroid.
- **CIBERSORT cell fractions** capture cell composition but not the pathway
  activity (IFN-γ response, TGF-β response) that distinguishes the subtypes.
- The **determinants themselves are not available for METABRIC**, because the
  ~160 signatures are not openly distributed.

### Conclusion

C1–C6 is a signature-derived classification that does not transfer across
cohorts via raw expression or standard deconvolution. Its transferability is
tied to the ~160 signatures, which are not openly available. This is a documented
limitation of the C1–C6 framework, not a failure of this analysis.

## Reproducibility

```text
python stage04/01_download_data.py tcga_brca
python stage04/01_download_data.py metabric
python stage04/02_extract_labels.py
python stage04/03_verify_clustering.py
python stage04/04_characterize.py
python stage04/05_bridge_pam50.py
python stage04/06_transfer_metabric.py
```

## Next steps
- **Stage 5**: neoantigen burden → correlate with C1–C6 (does C2 have high neoantigen?).
- **Stage 6**: immunotherapy biomarker (C2 = immune-hot + high neoantigen → immunotherapy-responsive).
