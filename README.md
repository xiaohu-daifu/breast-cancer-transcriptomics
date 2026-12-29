# Platform transferability of the C1–C6 immune-subtype classifier

A reproducible computational biology project that documents **why a widely-used
immune-subtype classifier fails to transfer across expression platforms**, and
the immunotherapy-relevant context that makes that failure matter.

## Research Question

> **Does the C1–C6 immune-subtype classifier transfer across expression platforms,
> and if not, why?**

## The story

**Finding** *(complete)* — the official C1–C6 classifier does **not** transfer
from RNA-seq (TCGA) to microarray (METABRIC): it collapses to C4 (52.6% vs
8.5%). The mechanism is **gene-rank instability**: the classifier's 101 genes
show only Spearman rho = 0.46 rank agreement across platforms, and **44.3% of
its gene-pair features (43 of 97) flip direction** — so the classifier is
largely seeing reversed features on microarray.

**Context** *(complete)* — Thorsson's **C1–C6 immune subtypes** classify tumor
immune microenvironments across cancer types. In breast cancer, the IFN-γ
dominant **C2** subtype is the clinically relevant one: it is immune-hot, carries
the highest TMB and aneuploidy, scores highest on immunotherapy-response
signatures (GEP, IFN-γ, PD-L1), and is enriched in Basal/TNBC (~60%).

**Secondary caveat** *(complete)* — the TCGA BRCA immune-subtype data include
138 normal-adjacent samples, which inflate neoantigen-subtype associations.

## Approach (stage map)

```text
Breast cancer transcriptomic datasets
                │
                ▼
         _Stages 1–3_
  Molecular subtype biology      (context: GSE45827 DE + pathways)
                │
                ▼
            _Stage 4_
  Characterize C1–C6 + transferability + mechanism
                │
                ▼
            _Stage 5_
  Neoantigen / TMB burden
                │
                ▼
            _Stage 6_
  Immunotherapy-response signatures (context)
```

## Current status

- **Stages 1–3 complete**: data QC, differential expression, pathway enrichment
  on GSE45827 (`stage01/`, `stage02/`, `stage03/`).
- **Stage 4 complete**: characterized the C1–C6 immune subtypes, documented the
  transferability failure, and identified the gene-rank mechanism
  (`stage04/`).
- **Stages 5–6 complete**: neoantigen/TMB correlation and immunotherapy-response
  signatures — the context for why C2 matters (`stage05/`, `stage06/`).
- **Manuscript drafted**: `manuscript/main-text.md`.

## Preprint goal

The project culminates in a preprint:

> **"Gene-rank instability explains why the C1–C6 immune-subtype classifier
> fails to transfer across RNA-seq and microarray platforms."**

The intended contribution: document that the widely-used C1–C6 classifier does
not transfer across expression platforms, and identify the mechanism — the
rank-based pair features are unstable across platforms, with 44.3% of them
flipping direction.

## Scoping

- **Partial reproduction**: I use Thorsson's published determinant scores and
  subtype labels; I did not re-derive the single-sample gene-set scores (ssGSEA)
  from raw expression.
- **Transferability finding**: C1–C6 does not transfer to METABRIC via raw
  expression, CIBERSORT fractions, or the authors' own classifier (which
  reproduces the TCGA-BRCA labels as an internal-consistency check but collapses
  to C4 on the microarray platform). The mechanism is gene-rank instability.
- **Characterization as context, not contribution**: the C2 characterization
  re-confirms Thorsson et al. 2018 and is included as motivation, not as the
  novel finding.
- **Inferred, not trial-predicted**: immunotherapy relevance is inferred from
  known response signatures (TMB, T-cell-inflamed GEP, PD-L1), not a direct
  trial-response prediction.

## Note on the Stage 4 paper choice

My original roadmap suggested reproducing TCGA (2012) or PAM50 (2009). I
instead selected **Thorsson et al. 2018** (*Immunity*), which classifies tumors
into six immune subtypes (C1–C6) from TCGA data. Candidate alternatives (Bagaev
et al. 2021; Sammut et al. 2022) were rejected after verification: Bagaev is a
commercial (BostonGene) product with paywalled, non-deposited data; Sammut's
primary data is EGA-controlled. Thorsson is fully open (free full text and
supplementary, TCGA data) and directly feeds the project's immune focus.
