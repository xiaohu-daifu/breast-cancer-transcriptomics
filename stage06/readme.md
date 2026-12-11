# Stage 6: Immunotherapy biomarker

## Goal

Test whether the immune-hot C2 subtype is also the immunotherapy-responsive
subtype, by combining three lines of evidence:

1. Immune-hot (Stage 4): C2 is enriched for CD8 T cells and lymphocytes.
2. Genomic burden (Stage 5): C2 has the highest TMB and neoantigen burden.
3. Immunotherapy-response signatures (this stage): C2 should score highest on the
   known response biomarkers (T-cell-inflamed GEP, IFN-gamma, PD-L1).

## Why this matters

Checkpoint-blockade response is associated with three features: immune
infiltration (T-cell-inflamed), high TMB/neoantigen, and expression of the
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

C2 carries all three immunotherapy-response signatures:

| Signature | Kruskal-Wallis p | C2 median | vs C1 | vs C3 | vs C4 | vs C6 |
|---|---:|---:|---:|---:|---:|---:|
| T-cell-inflamed GEP | 5.6e-75 | 9.11 | 6.1e-49 | 1.5e-22 | 1.7e-40 | 1.4e-02 |
| IFN-gamma | 2.4e-81 | 9.91 | 2.0e-58 | 5.5e-35 | 2.6e-38 | 7.9e-05 |
| PD-L1 (CD274) | 1.8e-49 | 5.12 | 5.0e-42 | 4.4e-15 | 1.6e-20 | 8.9e-02 (n.s.) |

Combined with Stages 4-5 (immune-hot + high TMB/neoantigen), C2 carries all
three features predictive of immunotherapy response. The one caveat: C2 vs C6
PD-L1 is not significant, so C6 is also partly immune-active (via a
TGF-beta-suppressed program).

## Next steps

- The project culminates in `manuscript/main-text.md`.
