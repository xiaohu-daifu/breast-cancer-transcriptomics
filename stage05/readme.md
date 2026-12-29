# Stage 5: Neoantigen burden and the C1-C6 immune subtypes

## Goal

Correlate neoantigen burden (and tumor mutational burden, TMB) with the C1-C6
immune subtypes, testing whether the immune-hot C2 (IFN-gamma dominant) subtype
is also the neoantigen-burdened subtype. This is the first step toward the
immunotherapy-biomarker claim (Stage 6).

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
| TCGA-BRCA mutation MAF | cBioPortal / GDC | not yet downloaded |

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

2. **Extension**: compute neoantigen burden de novo from the TCGA mutation MAF,
   demonstrating the neoantigen-prediction pipeline (HLA typing + peptide-MHC
   binding via MHCflurry or netMHCpan). This is the TRON/BioNTech-relevant skill.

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
effect is the smallest of the three.

## De-novo TMB (done)

I computed TMB de novo from the TCGA-BRCA mutation MAF (84,226 nonsilent
mutations), independent of the published values. This validates the primary
finding on tumor-only data: **C2 has the highest TMB** (median 1.67 vs
0.90-1.43 for other subtypes), significant across subtypes (Kruskal-Wallis
p = 9.4e-17) and in every pairwise C2 comparison (all p < 3.4e-3).

## De-novo neoantigen prediction (blocked, optional)

The full neoantigen pipeline (mutation -> peptide -> MHC binding via MHCflurry)
was not completed: MHCflurry could not be installed (heavy tensorflow dependency
at the time). This is an optional skill-add, not really required for the finding, which
is already established from the published neoantigen values (primary analysis)
and the de-novo TMB.

Note: MHCflurry has since (v2.2.0+) moved from a TensorFlow/Keras backend to
PyTorch, so the de-novo neoantigen step is now more feasible to install and run.

## Next steps

- Stage 6 completes the arc; see `stage06/`.
- The project culminates in `manuscript/main-text.md`.
