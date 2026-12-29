#!/usr/bin/env Rscript
# Stage 4, Phase 13: dump the classifier's gene-pair features.
#
# The ImmuneSubtypeClassifier uses rank-based pair features (gene_a > gene_b).
# This extracts the model's pair_list into a CSV for the pair-flip analysis.
#
# Usage: Rscript stage04/13_dump_pairs.R [model_path]

suppressMessages(library(ImmuneSubtypeClassifier))

args <- commandArgs(trailingOnly = TRUE)
model_path <- if (length(args) >= 1) args[1] else
  file.path("_classifier_tmp", "model", "immune_optimized_99_pairs.rds")

model <- readRDS(model_path)
pl <- model$pair_list

# pair_list is a flat vector; consecutive entries form a pair.
stopifnot(length(pl) %% 2 == 0)
gene_a <- pl[seq(1, length(pl), by = 2)]
gene_b <- pl[seq(2, length(pl), by = 2)]
pairs <- data.frame(gene_a = gene_a, gene_b = gene_b, stringsAsFactors = FALSE)

out <- "stage04/results/classifier_pairs.csv"
write.csv(pairs, out, row.names = FALSE)

cat("Model pair_list length:", length(pl), "\n")
cat("Number of pairs:", nrow(pairs), "\n")
cat("Unique genes:", length(unique(pl)), "\n")
cat("Wrote", out, "\n")
