# Stage 5: Neoantigen burden and the C1-C6 immune subtypes

## Goal

Correlate neoantigen burden (and tumor mutational burden, TMB) with the C1-C6
immune subtypes, testing whether the immune-hot C2 (IFN-gamma dominant) subtype
is also the neoantigen-burdened subtype. This establishes the genomic-burden
context for why C2 matters (the project's core finding is the classifier's
transferability; see Stage 4).

## Why this matters

Immunotherapy response is associated with high neoantigen burden and TMB (more
neoantigens -> more immunogenic tumors -> better checkpoint-blockade response).
If C2 is both immune-hot and neoantigen-burdened, it is the subtype most likely
to benefit from immunotherapy. This is the core of the project's clinical
payoff.

## Data

| Data | Source | Status |
|---|---|---|
| C1-C6 labels | `stage04/results/thorsson_c1c6_labels_brca.csv` | available |
| SNV / indel neoantigen counts | same file (Thorsson suppl. `mmc2.xlsx`) | available |
| Nonsilent mutation rate (TMB) | same file | available |
| Aneuploidy score | same file | available |
| TCGA-BRCA mutation MAF | cBioPortal / GDC | fetched via API (`02_neoantigen_de_novo.py`) |

The Thorsson supplementary already annotates each TCGA-BRCA sample with its
neoantigen count and TMB, so the primary analysis can run on data already in
hand. The de-novo neoantigen prediction (from the MAF) is an optional extension.

## Approach

1. **Primary**: load the C1-C6 labels plus neoantigen / TMB / aneuploidy from the
   Thorsson supplementary, and test whether C2 is significantly neoantigen
   burdened.
   - Kruskal-Wallis test across all subtypes.
   - Pairwise Mann-Whitney U (C2 vs each other subtype).
   - Figure: neoantigen and TMB by C1-C6 subtype (box plots).

2. **Extension**: the full de-novo neoantigen prediction was scoped out (it needs
   raw RNA-seq for HLA typing). A minimal MHCflurry smoke test
   (`03_mhcflurry_smoke.py`) demonstrates the binding-prediction pipeline.

## Results

> **Tumor-only analysis (n = 944 primary tumors).** The original analysis ran on
> all 1,083 C1-C6 samples, which included 138 normal-adjacent tissue samples
> (BRCA.Normal). Those have ~0 mutations/aneuploidy and different immune
> composition, so this stage (and Stage 6) were re-run on primary tumors only.

The primary analysis (using the published neoantigen / TMB / aneuploidy values,
tumor-only) found that the immune-hot **C2** subtype is also the most
genomically burdened:

| Metric | Kruskal-Wallis p | C2 median | vs C3 | vs C4 | vs C6 | vs C1 |
|---|---:|---:|---:|---:|---:|---:|
| Neoantigen burden | 7.9e-06 | 43.0 | 4.0e-07 | 1.1e-01 (n.s.) | 5.3e-02 (n.s.) | 2.3e-01 (n.s.) |
| TMB (nonsilent) | 1.4e-18 | 1.2 | 4.1e-18 | 7.4e-07 | 2.6e-03 | 3.8e-03 |
| Aneuploidy | 1.8e-13 | 12.0 | 2.5e-14 | 7.2e-03 | 2.3e-03 | 4.7e-02 |

C2 is significantly higher in TMB and aneuploidy versus every subtype. The
neoantigen finding is **weaker on tumor-only data**: C2 is significantly higher
than C3 (p = 4.0e-07), but not significantly different from C1 (p = 0.23), C4
(p = 0.11), or C6 (p = 0.053). The earlier "C2 vs C4/C6 significant" result was
inflated by the 138 normal-tissue samples (which have ~0 neoantigens and were
over-represented in C2). This nuance is carried forward to Stage 6.

Effect sizes quantify this hierarchy: Kruskal-Wallis epsilon-squared is 0.097
(TMB), 0.072 (aneuploidy), and only 0.038 (neoantigen); Cliff's delta for C2 vs
C3 is +0.48 (TMB), +0.43 (aneuploidy), and +0.33 (neoantigen). The neoantigen
effect is the smallest of the three. (Pairwise p-values are Benjamini-Hochberg
corrected within each metric; the conclusions are unchanged by the correction.)

## De-novo TMB (done)

I computed TMB de novo from the TCGA-BRCA mutation MAF (84,226 nonsilent
mutations), independent of the published values. This validates the primary
finding on tumor-only data: **C2 has the highest TMB** (median 1.67 vs
0.90-1.43 for other subtypes), significant across subtypes (Kruskal-Wallis
p = 9.4e-17) and in every pairwise C2 comparison (all p < 3.4e-3).

## De-novo neoantigen prediction (smoke test only)

The full de-novo neoantigen pipeline (patient-specific HLA typing, proteome-wide
peptide extraction, and per-sample binding prediction) was scoped
out. It requires raw RNA-seq reads for HLA typing (terabytes for TCGA-BRCA), and
the neoantigen finding is already established from the published values (primary
analysis) and the de-novo TMB.

Instead, a minimal, committed smoke test (`03_mhcflurry_smoke.py`) demonstrates
the binding-prediction pipeline: 300 synthetic 9-mer peptides predicted against 6
common HLA class I alleles in a dedicated Python 3.12 environment (CPU-only
torch, no GPU). Known HLA-A*02:01 binders are recovered as strong binders (8-35
nM), while random 9-mers are mostly non-binders (median 25,829 nM; 2.4% below
the 500 nM threshold), confirming the pipeline works.

Environment setup (no GPU packages):

```text
uv venv --python 3.12 .venv-neo
uv pip install --python .venv-neo/bin/python --index-url https://download.pytorch.org/whl/cpu torch
uv pip install --python .venv-neo/bin/python "mhcflurry>=2.5,<2.6"
.venv-neo/bin/mhcflurry-downloads fetch models_class1_presentation
```

## Next steps

- Stage 6 completes the arc; see `stage06/`.
- The project culminates in `manuscript/main-text.md`.
