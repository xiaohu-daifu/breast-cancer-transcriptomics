# Breast Cancer: From Molecular Subtype to Immunotherapy

A reproducible computational biology project that bridges breast cancer molecular
subtypes, the immune microenvironment, and immunotherapy response.

## Research Question

> **How do breast cancer molecular subtypes (PAM50) shape the immune landscape, and
> can a transferable immune-subtype system (C1–C6) identify the tumors most likely
> to benefit from immunotherapy?**

## The story in three acts

**Act 1 · The molecular landscape** *(complete)*

Breast cancer molecular subtypes (Luminal A/B, HER2, Basal) have distinct
transcriptional programs, established via differential expression and pathway
enrichment on GSE45827 (Stages 1–3).

**Act 2 · The immune landscape** *(in progress)*

An orthogonal system, Thorsson's **C1–C6 immune subtypes**, captures the tumor
microenvironment. I characterize it in breast cancer, **bridge it to molecular
subtypes (PAM50 ↔ C1–C6)**, and **transfer it across cohorts and platforms
(TCGA → METABRIC)**.

**Act 3 · The clinical payoff** 

The immune subtypes, especially the immune-hot **C2 (IFN-γ dominant)**, mark
tumors enriched for **neoantigen burden, TMB, and T-cell-inflamed signatures**,
the features that predict **immunotherapy response**.

## Approach (stage map)

```text
Breast cancer transcriptomic datasets
                │
                ▼
         _Stages 1–3_
  Molecular subtype biology      (complete: GSE45827 DE + pathways)
                │
                ▼
            _Stage 4_
  Reproduce + characterize C1–C6 (partial reproduction)
                │
                ▼
            _Stage 5_
  Bridge: PAM50 ↔ C1–C6 mapping
                │
                ▼
            _Stage 6_
  Transfer: C1–C6 → METABRIC (nearest-centroid)
                │
                ▼
            _Stage 7_
  Robustness: cross-platform / batch
                │
                ▼
            _Stage 8_
  Interpretability: gene drivers (SHAP)
                │
                ▼
            _Stage 9_
  Neoantigen burden + TMB
                │
                ▼
            _Stage 10_
  Immunotherapy biomarker        (the headline)
```

## Current status

- **Stages 1–3 complete**: data QC, differential expression, pathway enrichment
  on GSE45827 (`stage01/`, `stage02/`, `stage03/`).
- **Stage 4 in progress**: partial reproduction of Thorsson et al. 2018 (C1–C6
  immune subtypes) using the published determinants + labels; TCGA-BRCA and
  METABRIC expression + clinical are downloaded (`stage04/`).

## Preprint goal

The project culminates in a preprint:

> **"Characterization and cross-cohort transfer of the TCGA immune subtypes
> (C1–C6) in breast cancer, as an immunotherapy biomarker."**

The intended contribution: C1–C6 subtypes validated across cohorts and platforms
identify a subset of **immune-hot** breast tumors with neoantigen burden, TMB,
and T-cell-inflamed signatures predictive of immunotherapy response.

## Scoping

- **Partial reproduction**: I use Thorsson's published determinant scores and
  subtype labels; I did not re-derive the single-sample gene-set scores (ssGSEA)
  from raw expression.
- **Inferred, not trial-predicted**: immunotherapy sensitivity is inferred from
  known response biomarkers (neoantigen, TMB, T-cell-inflamed GEP, PD-L1) rather
  than a direct trial-response prediction (breast-cancer immunotherapy trial
  transcriptomics is largely controlled-access).
- **The bridge is the glue**: the PAM50 ↔ C1–C6 mapping is what makes Stages 1–3
  and Stage 4+ read as one project, not two.

## Note on the Stage 4 paper choice

The roadmap originally suggested reproducing TCGA (2012) or PAM50 (2009). I
instead selected **Thorsson et al. 2018** (*Immunity*), which classifies tumors
into six immune subtypes (C1–C6) from TCGA data. Candidate alternatives (Bagaev
et al. 2021; Sammut et al. 2022) were rejected after verification: Bagaev is a
commercial (BostonGene) product with paywalled, non-deposited data; Sammut's
primary data is EGA-controlled. Thorsson is fully open (free full text and
supplementary, TCGA data) and directly feeds the project's immune focus.
