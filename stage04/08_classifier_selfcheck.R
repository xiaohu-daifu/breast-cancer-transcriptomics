#!/usr/bin/env Rscript
# Stage 4, Phase 8: Self-check the classifier on TCGA-BRCA.
#
# Run callSubtypes on TCGA-BRCA expression and compare to the published
# Thorsson C1-C6 labels. This confirms the classifier (and my data pipeline)
# reproduce the ground truth before I trust its METABRIC transfer.

suppressMessages({
  library(data.table)
  library(ImmuneSubtypeClassifier)
})

args <- commandArgs(trailingOnly = TRUE)
model_path <- if (length(args) >= 1) args[1] else
  file.path("_classifier_tmp", "model", "immune_optimized_99_pairs.rds")

model <- readRDS(model_path)
modelgenes <- unique(as.vector(unlist(model$pair_list)))

data("ebpp_gene", package = "ImmuneSubtypeClassifier", envir = environment())
gmap <- ebpp_genes_full[ebpp_genes_full$Symbol %in% modelgenes,
                        c("Symbol", "Entrez")]
e2s <- setNames(gmap$Symbol, as.character(gmap$Entrez))

# Load TCGA-BRCA expression (raw RSEM, genes x samples).
expr <- fread("data/tcga_brca/expression.csv.gz")
expr <- expr[entrezGeneId %in% gmap$Entrez]
expr[, symbol := e2s[as.character(entrezGeneId)]]
expr[, entrezGeneId := NULL]

sample_cols <- setdiff(names(expr), "symbol")
X <- as.data.frame(t(as.matrix(expr[, ..sample_cols])))
colnames(X) <- expr$symbol
X$Barcode <- substr(rownames(X), 1, 12)  # full barcode -> patient ID
X <- X[, c("Barcode", sort(setdiff(names(X), "Barcode"))), drop = FALSE]

res <- callSubtypes(X, model = model, geneid = "symbol", sampleid = "Barcode")
pred <- res$Pred

# Compare to published labels.
labels <- fread("stage04/results/thorsson_c1c6_labels_brca.csv")
labels[, barcode := substr(`TCGA Participant Barcode`, 1, 12)]
labels[, true := sub("C", "", `Immune Subtype`)]

pcall <- data.frame(Barcode = pred$SampleIDs, call = pred$BestCall)
ltrue <- data.frame(Barcode = labels$barcode, true = labels$true)
cmp <- merge(pcall, ltrue, by = "Barcode")

cmp$call <- as.integer(cmp$call)
cmp$true <- as.integer(cmp$true)
valid <- !is.na(cmp$true)
cat("\n=== Self-check: TCGA-BRCA classifier vs published labels ===\n")
cat("matched samples:", nrow(cmp), "\n")
cat("accuracy (valid labels):", round(mean(cmp$call[valid] == cmp$true[valid]), 4), "\n")
cat("N exact-correct:", sum(cmp$call[valid] == cmp$true[valid]), "\n\n")
cat("confusion matrix (rows = published, cols = predicted):\n")
print(table(true = cmp$true, call = cmp$call))
