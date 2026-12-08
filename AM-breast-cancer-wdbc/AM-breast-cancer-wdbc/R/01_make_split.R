# =============================================================================
# 01_make_split.R
# Creates the official train/test split. Run ONCE; the result (data/split.rds)
# is shared by every script so that all of us work on exactly the same rows.
# =============================================================================
# Stratified split (70% / 30%): 70% of the malignant and 70% of the benign
# tumours go to the training set, so both sets keep the original proportion of
# malignant tumours (37.3%). The test set (170 tumours) is used only once, at
# the very end (R/40_final_model.R), to estimate the performance of the chosen
# classifier on tumours that played no part in any decision.

suppressPackageStartupMessages(library(caret))
w <- read.csv("data/wdbc.data", header = FALSE)
y <- factor(w$V2, levels = c("M", "B"))

set.seed(2026)
idx <- createDataPartition(y, p = 0.7, list = FALSE)[, 1]
saveRDS(list(idx = idx), "data/split.rds")

cat("Training set:", length(idx), "tumours |", table(y[idx]), "(M, B)\n")
cat("Test set:    ", length(y) - length(idx), "tumours |", table(y[-idx]), "(M, B)\n")
