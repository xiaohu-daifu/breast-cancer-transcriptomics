# ============================================================
# Stage 02 (Phase 5): Batch-adjusted differential expression
# ============================================================
# For the two batch-clean contrasts (Basal vs HER2, Luminal A vs Luminal B),
# re-fit the limma model with processing `batch` as a covariate and compare the
# number of DEGs to the unadjusted model. The cross-batch contrasts
# (Basal/HER2 vs Luminal) cannot be adjusted, because batch is perfectly
# confounded with subtype there.

library(limma)

expression_file <- "data/GSE45827_expression.csv"
metadata_file  <- "data/GSE45827_metadata.csv"

expression <- read.csv(expression_file, check.names = FALSE, stringsAsFactors = FALSE)
metadata   <- read.csv(metadata_file,  check.names = FALSE, stringsAsFactors = FALSE)

probe_ids <- expression$ID_REF
expr <- as.matrix(expression[, -1])
mode(expr) <- "numeric"
rownames(expr) <- probe_ids
expr <- t(expr)  # samples x probes

rownames(metadata) <- metadata$sample_id
metadata <- metadata[rownames(expr), , drop = FALSE]
stopifnot(identical(rownames(expr), rownames(metadata)))

# Low-variance filter (same as 01_de_analysis.R).
probe_variance <- apply(expr, 2, var)
expr <- expr[, probe_variance > 0.1, drop = FALSE]
cat("Probes after variance filter:", ncol(expr), "\n\n")

count_degs <- function(fit2, coef) {
    res <- topTable(fit2, coef = coef, number = Inf,
                    adjust.method = "BH", sort.by = "P")
    sig <- res[res$adj.P.Val < 0.05 & abs(res$logFC) >= 1, ]
    list(n_sig = nrow(sig), n_up = sum(sig$logFC > 0), n_down = sum(sig$logFC < 0))
}

run_contrast <- function(subtypes, batch_levels, contrast_name, c1, c0) {
    sub <- metadata[metadata$subtype %in% subtypes, , drop = FALSE]
    E   <- expr[rownames(sub), , drop = FALSE]

    c0_s <- gsub(" ", "_", c0)
    c1_s <- gsub(" ", "_", c1)
    sub$subtype <- factor(gsub(" ", "_", sub$subtype), levels = c(c0_s, c1_s))
    sub$batch   <- factor(sub$batch)

    # Unadjusted model: ~ 0 + subtype
    design_unadj <- model.matrix(~ 0 + subtype, data = sub)
    colnames(design_unadj) <- gsub("subtype", "", colnames(design_unadj))
    fit_unadj <- lmFit(t(E), design_unadj)
    cm <- makeContrasts(contrasts = paste0(c1_s, "-", c0_s), levels = design_unadj)
    fit_unadj <- eBayes(contrasts.fit(fit_unadj, cm))
    r_unadj <- count_degs(fit_unadj, coef = 1)

    # Batch-adjusted model: ~ 0 + subtype + batch
    design_adj <- model.matrix(~ 0 + subtype + batch, data = sub)
    colnames(design_adj) <- gsub("subtype", "", colnames(design_adj))
    fit_adj <- lmFit(t(E), design_adj)
    cm_adj <- makeContrasts(contrasts = paste0(c1_s, "-", c0_s), levels = design_adj)
    fit_adj <- eBayes(contrasts.fit(fit_adj, cm_adj))
    r_adj <- count_degs(fit_adj, coef = 1)

    cat("== ", contrast_name, " (n =", nrow(sub), ") ==\n")
    cat(sprintf("  Unadjusted : %d DEGs (up %d / down %d)\n",
                r_unadj$n_sig, r_unadj$n_up, r_unadj$n_down))
    cat(sprintf("  Batch-adj. : %d DEGs (up %d / down %d)\n\n",
                r_adj$n_sig, r_adj$n_up, r_adj$n_down))

    invisible(list(unadj = r_unadj, adj = r_adj))
}

# Basal vs HER2 (both in batches 8-10; batch is NOT confounded within this pair).
run_contrast(c("Basal", "HER2"), c(8, 9, 10), "Basal vs HER2", "Basal", "HER2")

# Luminal B vs Luminal A (both in batches 1-5).
run_contrast(c("Luminal B", "Luminal A"), c(1, 2, 3, 4, 5),
             "Luminal B vs Luminal A", "Luminal B", "Luminal A")
