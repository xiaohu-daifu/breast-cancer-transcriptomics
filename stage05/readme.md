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

The primary analysis (using the published neoantigen / TMB / aneuploidy values)
found that the immune-hot **C2** subtype is also the most genomically burdened:

| Metric | Kruskal-Wallis p | C2 median | vs C3 | vs C4 | vs C6 | vs C1 |
|---|---:|---:|---:|---:|---:|---:|
| Neoantigen burden | 1.2e-05 | 44.0 | 8.3e-07 | 2.7e-02 | 4.3e-02 | 7.5e-02 (n.s.) |
| TMB (nonsilent) | 1.1e-20 | 1.2 | 2.2e-20 | 2.4e-06 | 1.7e-03 | 1.6e-03 |
| Aneuploidy | 2.2e-13 | 12.0 | 8.5e-15 | 3.1e-02 | 1.5e-03 | 1.8e-02 |

C2 is significantly higher in TMB and aneuploidy versus every subtype, and higher
in neoantigen burden versus C3/C4/C6. The one caveat: C2 versus C1 neoantigen
burden is not significant (p = 0.075), so C1 (wound healing) is also relatively
neoantigen-burdened. This nuance is carried forward to Stage 6.

## De-novo TMB (done)

I computed TMB de novo from the TCGA-BRCA mutation MAF (84,226 nonsilent
mutations across 1,005 samples), independent of the published values. This
validates the primary finding: **C2 has the highest TMB** (median 1.70 vs
0.90-1.43 for other subtypes), significant across subtypes (Kruskal-Wallis
p = 3.9e-19) and in every pairwise C2 comparison (all p < 1.4e-3).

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
