# Stage 6: Immunotherapy-response signatures

## Goal

Test whether the immune-hot C2 subtype is also the immunotherapy-responsive
subtype, by combining three lines of evidence:

1. Immune-hot (Stage 4): C2 is enriched for CD8 T cells and lymphocytes.
2. Genomic burden (Stage 5): C2 has the highest TMB and aneuploidy.
3. Immunotherapy-response signatures (this stage): C2 should score highest on the
   known response biomarkers (T-cell-inflamed GEP, IFN-gamma, PD-L1).

## Why this matters

Checkpoint-blockade response is associated with three features: immune
infiltration (T-cell-inflamed), high TMB, and expression of the
T-cell-inflamed gene expression profile (GEP) plus PD-L1. If C2 carries all of
them, it is the subtype most likely to benefit from immunotherapy.

## Data

| Data | Source | Status |
|---|---|---|
| C1-C6 labels | `stage04/results/thorsson_c1c6_labels_brca.csv` | available |
| TCGA-BRCA expression | `data/tcga_brca/expression.csv.gz` | available |
| De-novo TMB | `stage05/results/tcga_brca_tmb_de_novo.csv` | available |
| Neoantigen / TMB (published) | labels CSV | available |

## Immunotherapy-response signatures

- **T-cell-inflamed GEP** (18 genes, geometric mean): CCL5, CD27, CD274, CD276,
  CD8A, CMKLR1, CXCL9, CXCR6, HLA-DQA1, HLA-DRB1, HLA-E, IDO1, LAG3, NKG7,
  PDCD1LG2, PSMB10, STAT1, TIGIT.
- **IFN-gamma signature** (6 genes): IDO1, CXCL10, CXCL9, HLA-DRA, STAT1, IFNG.
- **PD-L1**: CD274 expression.

## Approach

1. Map the signature genes to Entrez IDs and score each sample (geometric mean).
2. Correlate GEP / IFN-gamma / PD-L1 with C1-C6 (Kruskal-Wallis + C2 vs others).
3. Combine with TMB to test the full "C2 is immunotherapy-responsive" hypothesis.

## Results

> **Tumor-only analysis (n = 940 primary tumors).** The scores were recomputed
> after excluding 138 normal-adjacent tissue samples, for consistency with the
> corrected Stage 5.

C2 carries all three immunotherapy-response signatures:

| Signature | Kruskal-Wallis p | C2 median | vs C1 | vs C3 | vs C4 | vs C6 |
|---|---:|---:|---:|---:|---:|---:|
| T-cell-inflamed GEP | 3.0e-65 | 9.04 | 1.1e-42 | 1.3e-19 | 2.2e-35 | 4.6e-02 |
| IFN-gamma | 6.6e-72 | 9.88 | 1.1e-51 | 3.7e-31 | 3.6e-33 | 7.3e-04 |
| PD-L1 (CD274) | 2.4e-44 | 5.10 | 5.2e-38 | 2.3e-13 | 5.2e-19 | 4.2e-02 |

Combined with Stages 4-5 (immune-hot + high TMB/aneuploidy), C2 carries all
three features predictive of immunotherapy response. The PD-L1 signal is the
weakest of the three (the C2 vs C6 difference is marginal, p = 0.042), so C6 is
also partly immune-active via a TGF-beta-suppressed program.

Effect sizes are large throughout: Kruskal-Wallis epsilon-squared is 0.33 (GEP),
0.36 (IFN-gamma), and 0.22 (PD-L1), with Cliff's delta up to +0.90 (GEP, C2 vs
C4) and +0.87 (IFN-gamma, C2 vs C4). (Pairwise p-values are Benjamini-Hochberg
corrected within each signature; the conclusions are unchanged by the correction.)

## Next steps

- The project culminates in `manuscript/main-text.md`.
