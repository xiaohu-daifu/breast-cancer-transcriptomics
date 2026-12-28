#!/usr/bin/env Rscript
# Stage 4, Phase 7: Transfer C1-C6 to METABRIC via the official classifier.
#
# Uses Thorsson's own ImmuneSubtypeClassifier (gibbsdavidl/ImmuneSubtypeClassifier)
# to assign C1-C6 to METABRIC (n = 1,980). This is the method the original team
# provides for external application, unlike the ad-hoc transfers in Phase 6.
#
# Prerequisites (see stage04/readme.md):
#   - R packages: ImmuneSubtypeClassifier, robencla, xgboost (< 2.0)
#   - The trained model file (immune_optimized_99_pairs.rds) from the repo.
#
# Usage:
#   Rscript stage04/07_classifier_transfer.R \
#     [model_path] [output_csv]

suppressMessages({
  library(data.table)
  library(ImmuneSubtypeClassifier)
})

args <- commandArgs(trailingOnly = TRUE)
model_path <- if (length(args) >= 1) args[1] else
  file.path("_classifier_tmp", "model", "immune_optimized_99_pairs.rds")
out_path <- if (length(args) >= 2) args[2] else
  file.path("stage04", "results", "metabric_c1c6_classifier.csv")

stopifnot(file.exists(model_path))

# 1. Load the model and its gene map (Symbol <-> Entrez).
message("Loading model from ", model_path)
model <- readRDS(model_path)
modelgenes <- unique(as.vector(unlist(model$pair_list)))

data("ebpp_gene", package = "ImmuneSubtypeClassifier", envir = environment())
gmap <- ebpp_genes_full[ebpp_genes_full$Symbol %in% modelgenes,
                        c("Symbol", "Entrez")]
e2s <- setNames(gmap$Symbol, as.character(gmap$Entrez))
message("Model genes: ", length(modelgenes))

# 2. Read METABRIC expression (genes in rows, samples in columns).
message("Reading METABRIC expression...")
expr <- fread("data/metabric/expression.csv.gz")

# 3. Subset to the model genes and map Entrez -> Symbol.
expr <- expr[entrezGeneId %in% gmap$Entrez]
expr[, symbol := e2s[as.character(entrezGeneId)]]
expr[, entrezGeneId := NULL]

# 4. Transpose -> samples in rows, genes (symbols) in columns.
sample_cols <- setdiff(names(expr), "symbol")
X <- as.data.frame(t(as.matrix(expr[, ..sample_cols])))
colnames(X) <- expr$symbol
X$Barcode <- rownames(X)
X <- X[, c("Barcode", sort(setdiff(names(X), "Barcode"))), drop = FALSE]

# 5. Classify.
message("Running callSubtypes on ", nrow(X), " samples...")
res <- callSubtypes(X, model = model, geneid = "symbol", sampleid = "Barcode")
pred <- res$Pred

# 6. Save predictions.
dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
fwrite(pred, out_path)
message("Saved ", nrow(pred), " predictions to ", out_path)
print(table(BestCall = pred$BestCall))
