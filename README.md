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

**Act 2 · The immune landscape** *(complete)*

An orthogonal system, Thorsson's **C1–C6 immune subtypes**, captures the tumor
microenvironment. I characterize it in breast cancer, **bridge it to molecular
subtypes (PAM50 ↔ C1–C6)**, and document that it does **not transfer cleanly
to an independent cohort** (a transferability limitation).

**Act 3 · The clinical payoff** *(complete)*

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
  Characterize C1–C6  (6 phases)
                │
                ▼
            _Stage 5_
  Neoantigen burden → correlate with C1–C6
                │
                ▼
            _Stage 6_
  Immunotherapy biomarker        (the headline)
```

## Current status

- **Stages 1–3 complete**: data QC, differential expression, pathway enrichment
  on GSE45827 (`stage01/`, `stage02/`, `stage03/`).
- **Stage 4 complete**: characterized the C1–C6 immune subtypes and documented
  the transferability limitation (`stage04/`).
- **Stages 5–6 complete**: neoantigen/TMB correlation and the immunotherapy
  biomarker (`stage05/`, `stage06/`).
- **Manuscript drafted**: `manuscript/main-text.md`.

## Preprint goal

The project culminates in a preprint:

> **"Characterization of the TCGA immune subtypes (C1–C6) in breast cancer as an
> immunotherapy biomarker, with a documented transferability limitation."**

The intended contribution: characterize C1–C6 in breast cancer, identify the
**immune-hot** C2 subtype (high neoantigen burden, TMB, and T-cell-inflamed
signatures predictive of immunotherapy response), and document that the
classification does not transfer across cohorts via standard methods.

## Scoping

- **Partial reproduction**: I use Thorsson's published determinant scores and
  subtype labels; I did not re-derive the single-sample gene-set scores (ssGSEA)
  from raw expression.
- **Transferability limitation**: C1–C6 does not transfer to METABRIC via raw
  expression or CIBERSORT fractions (only via the signature-derived determinants,
  which are not openly available). This is documented, not hidden.
- **Inferred, not trial-predicted**: immunotherapy sensitivity is inferred from
  known response biomarkers (neoantigen, TMB, T-cell-inflamed GEP, PD-L1) rather
  than a direct trial-response prediction (breast-cancer immunotherapy trial
  transcriptomics is largely controlled-access).
- **The bridge is the glue**: the PAM50 ↔ C1–C6 mapping is what makes Stages 1–3
  and Stage 4+ read as one project, not two.

## Note on the Stage 4 paper choice

My original roadmap suggested reproducing TCGA (2012) or PAM50 (2009). I
instead selected **Thorsson et al. 2018** (*Immunity*), which classifies tumors
into six immune subtypes (C1–C6) from TCGA data. Candidate alternatives (Bagaev
et al. 2021; Sammut et al. 2022) were rejected after verification: Bagaev is a
commercial (BostonGene) product with paywalled, non-deposited data; Sammut's
primary data is EGA-controlled. Thorsson is fully open (free full text and
supplementary, TCGA data) and directly feeds the project's immune focus.
