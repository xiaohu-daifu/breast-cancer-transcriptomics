# Stage 4: Characterize & transfer the TCGA immune subtypes (C1-C6)

## Goal

Characterize Thorsson's C1–C6 immune subtypes in breast cancer and document
**why** the classifier fails to transfer across platforms (gene-rank
instability), the core finding of the project's preprint.

This is a **partial reproduction**: I use Thorsson's published determinant
scores and subtype labels, rather than re-deriving the single-sample gene-set
scores (ssGSEA) from raw expression.

## Preprint contribution

> **"Gene-rank instability explains why the C1–C6 immune-subtype classifier
> fails to transfer across RNA-seq and microarray platforms."**

- Verify the C1–C6 structure is recoverable from the determinants (re-clustering).
- Characterize C1–C6 in BRCA: distribution, PAM50 mapping, survival, immune-cell composition.
- Document that C1–C6 does not transfer to METABRIC, and identify the mechanism: **44.3% of the classifier's 99 gene-pair features flip direction** across platforms (gene-rank instability).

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
| 7 | `07_classifier_transfer.R` | Transfer via the official ImmuneSubtypeClassifier | Done (still fails) |
| 8 | `08_classifier_selfcheck.R` | Self-check the classifier on TCGA-BRCA | Done (100%) |
| 9 | `09_classifier_validate.py` | Distribution-comparison figure | Done |
| 10 | `10_logistic_recovery.py` | Supervised recovery from determinants (CV) | Done (88%) |
| 11 | `11_cox_survival.py` | Cox proportional-hazards survival | Done (n.s.) |
| 12 | `12_gene_rank_transfer.py` | Gene-rank agreement figure (Spearman rho = 0.46) | Done |
| 13 | `13_dump_pairs.R` | Dump the classifier's 99 gene-pair features | Done |
| 14 | `14_pair_flip_rate.py` | Pair-flip rate across platforms | Done (44.3%) |

## Verification result (Phase 3)

I attempted to re-derive C1–C6 by re-clustering the five determinants:

| Setting | ARI vs published C1–C6 |
|---|---|
| BRCA-only, 5 determinants, Ward | 0.16 |
| Full pan-cancer (9,126), Ward / K-means | 0.26 / 0.29 |
| Full pan-cancer, +leukocyte/aneuploidy/neoantigen | 0.17 / 0.21 |

The determinants **do** encode the subtypes — a supervised logistic regression
recovers C1–C6 at **88% cross-validated accuracy** (C1–C4 recovered well; C6
hardest at 35%), and the per-subtype determinant means match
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

### Why the transfer failed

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

### Conclusion (ad-hoc methods)

Nearest-centroid, logistic regression, and CIBERSORT transfer all drift toward
the "generic" C4 (lymphocyte-depleted) subtype. This suggested the subtypes are
not recoverable from raw expression alone. I then tested the authors' own
classifier (below) to confirm whether this is a property of my methods or of the
framework itself.

## Official-classifier transfer (Phases 7–9)

To rule out that the Phase 6 failure was an artifact of my transfer methods, I
installed the official `ImmuneSubtypeClassifier` R package (gibbsdavidl, the
Thorsson-lab tool) and applied it to both cohorts.

### Self-check on TCGA-BRCA (Phase 8)

The classifier reproduces the published labels **exactly** (100% accuracy,
1,079/1,079 samples; perfect diagonal confusion matrix). This is an
internal-consistency check, not independent validation: the classifier was
trained on TCGA pan-cancer data that includes BRCA. It nonetheless confirms my
data pipeline (gene mapping, orientation, and platform handling).

### Transfer to METABRIC (Phase 7)

The classifier does **not** reproduce the TCGA-BRCA distribution on METABRIC
(n = 1,980; TCGA ground truth = primary tumors, n = 944):

| Subtype | TCGA-BRCA (ground truth) | METABRIC (official classifier) |
|---|---|---|
| C1 | 34.6% | 0.4% |
| C2 | 36.5% | 37.1% |
| C3 | 16.7% | 8.6% |
| C4 | 8.5% | 52.6% |
| C5 | 0% | 0.05% |
| C6 | 3.6% | 1.2% |

C4 is over-assigned (52.6% vs 8.5%) and C1 collapses (0.4% vs 34.6%).

### Conclusion

The official classifier reproduces the subtypes perfectly on the TCGA RNA-seq
platform but fails to transfer to the METABRIC microarray platform, collapsing
to C4. This failure is **consistent in direction** with the ad-hoc Phase 6
methods (which also over-assigned C4). The limitation is therefore a property of
the C1–C6 framework and its training platform, not of any particular transfer
method.

The mechanism is **gene-rank instability**. The classifier uses 99 rank-based
gene-pair features (`gene_a > gene_b`), and the 101 genes are only moderately
rank-correlated across platforms (Spearman rho = 0.46; Phase 12). Directly,
**44.3% of the 99 pair features flip their majority direction** between RNA-seq
and microarray (Phase 14), so the classifier is largely seeing reversed features
on METABRIC and collapses toward the generic C4 subtype. A second, non-exclusive
factor is that C1–C6 was defined from the signature-derived determinants, which
are not openly available, so no platform-agnostic transfer is possible without
recomputing them.

## Reproducibility

```text
python stage04/01_download_data.py tcga_brca
python stage04/01_download_data.py metabric
python stage04/02_extract_labels.py
python stage04/03_verify_clustering.py
python stage04/04_characterize.py
python stage04/05_bridge_pam50.py
python stage04/06_transfer_metabric.py
Rscript stage04/07_classifier_transfer.R
Rscript stage04/08_classifier_selfcheck.R
python stage04/09_classifier_validate.py
python stage04/10_logistic_recovery.py
python stage04/11_cox_survival.py
Rscript stage04/13_dump_pairs.R
python stage04/12_gene_rank_transfer.py
python stage04/14_pair_flip_rate.py
```

Phase 7–8 require the R packages `ImmuneSubtypeClassifier`, `robencla`, and
`xgboost` (< 2.0), plus the trained model file `immune_optimized_99_pairs.rds`
from the classifier's GitHub repository. Install with:

```r
install.packages("remotes")
remotes::install_version("xgboost", version = "1.7.8.1")   # models need xgboost < 2.0
remotes::install_github("gibbsdavidl/robencla")
remotes::install_github("gibbsdavidl/ImmuneSubtypeClassifier")
```

The scripts accept the model path as a command-line argument, e.g.
`Rscript stage04/07_classifier_transfer.R path/to/immune_optimized_99_pairs.rds`.

## Next steps
- Stages 5 and 6 provide the context (neoantigen/TMB, immunotherapy-response signatures) for why the C2 subtype matters.
- The project culminates in `manuscript/main-text.md`, which foregrounds the transferability finding.
