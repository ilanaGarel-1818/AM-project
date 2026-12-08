# =============================================================================
# 10_data_description.R
# Preliminary analysis (1/4): data quality, class balance, description of each
# variable and how well each one separates the two diagnoses on its own.
# Training set only (399 tumours): the test set is not looked at.
# =============================================================================
source("R/00_setup.R")

# ---- 1. Data checks ------------------------------------------------------------
raw <- read.csv("data/wdbc.data", header = FALSE)
checks <- data.frame(
  check = c("Tumours (rows)", "Variables", "Malignant", "Benign",
            "Missing values", "Duplicated patient ids", "Duplicated rows (variables)",
            "Variables with zeros", "Rows with at least one zero"),
  value = c(nrow(wdbc), ncol(wdbc) - 1, sum(wdbc$diagnosis == "M"), sum(wdbc$diagnosis == "B"),
            sum(is.na(wdbc)), sum(duplicated(raw$V1)), sum(duplicated(wdbc[, -1])),
            sum(colSums(wdbc[, -1] == 0) > 0), sum(rowSums(wdbc[, -1] == 0) > 0)))
print(checks, row.names = FALSE)
save_tab(checks, "tab_data_checks")

# Zeros appear only in concavity and concave points (and so in nothing else):
# a nucleus whose contour has no concave part. They are genuine values, not
# missing data, and they occur only in benign tumours.
zeros <- data.frame(variable = names(Xtr), zeros_M = colSums(Xtr[ytr == "M", ] == 0),
                    zeros_B = colSums(Xtr[ytr == "B", ] == 0))
zeros <- zeros[zeros$zeros_M + zeros$zeros_B > 0, ]
print(zeros, row.names = FALSE)
save_tab(zeros, "tab_zeros_train")

# ---- 2. Class balance in the training and test sets ---------------------------
bal <- data.frame(set = rep(c("Training (n = 399)", "Test (n = 170)"), each = 2),
                  diagnosis = factor(rep(c("M", "B"), 2), levels = c("M", "B")),
                  n = c(table(ytr)[c("M", "B")], table(yte)[c("M", "B")]))
bal$pct <- ave(bal$n, bal$set, FUN = function(x) 100 * x / sum(x))
p_bal <- ggplot(bal, aes(set, n, fill = diagnosis)) +
  geom_col(position = "dodge", width = 0.65) +
  geom_text(aes(label = sprintf("%d (%.1f%%)", n, pct)), position = position_dodge(0.65),
            vjust = -0.4, size = 3.4) +
  scale_fill_manual(values = col_diag, labels = lab_diag, name = NULL) +
  labs(title = "Class balance after the stratified 70/30 split",
       subtitle = "Both sets keep the original proportion of malignant tumours (37.3%)",
       x = NULL, y = "Number of tumours") + theme_proj
save_fig(p_bal, "fig_class_balance", w = 6.5, h = 4.5)

# ---- 3. Descriptive statistics by class ---------------------------------------
desc <- do.call(rbind, lapply(names(Xtr), function(v) {
  x <- Xtr[[v]]
  data.frame(variable = v, block = block_of(v),
             mean_M = mean(x[ytr == "M"]), sd_M = sd(x[ytr == "M"]), median_M = median(x[ytr == "M"]),
             mean_B = mean(x[ytr == "B"]), sd_B = sd(x[ytr == "B"]), median_B = median(x[ytr == "B"]),
             ratio_means_M_B = mean(x[ytr == "M"]) / mean(x[ytr == "B"]))
}))
save_tab(desc, "tab_descriptives_by_class")

# ---- 4. Univariate separation ----------------------------------------------------
# AUC: probability that a randomly chosen malignant tumour has a larger value
#      than a randomly chosen benign one (0.5 = no separation, 1 = perfect).
# d:   difference of class means in units of the pooled standard deviation.
pooled_sd <- function(x) sqrt(((sum(ytr == "M") - 1) * var(x[ytr == "M"]) +
                               (sum(ytr == "B") - 1) * var(x[ytr == "B"])) / (length(x) - 2))
uni <- data.frame(variable = names(Xtr), block = block_of(names(Xtr)), feature = feat_of(names(Xtr)),
                  AUC = sapply(Xtr, auc_of),
                  d = sapply(Xtr, function(x) (mean(x[ytr == "M"]) - mean(x[ytr == "B"])) / pooled_sd(x)))
uni$AUC_dir <- pmax(uni$AUC, 1 - uni$AUC)                   # separation regardless of direction
uni$higher_in <- ifelse(uni$d > 0, "M", "B")
uni <- uni[order(-uni$AUC_dir), ]
print(head(uni[, c("variable", "AUC_dir", "d", "higher_in")], 10), row.names = FALSE)
save_tab(uni, "tab_univariate_separation")

uni$variable <- factor(uni$variable, levels = rev(uni$variable))
p_auc <- ggplot(uni, aes(AUC_dir, variable, fill = block)) + geom_col(width = 0.75) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = col_block, name = "Summary") +
  coord_cartesian(xlim = c(0.45, 1)) +
  labs(title = "How well does each variable separate malignant from benign on its own?",
       subtitle = "Univariate AUC on the training set (0.5 = no separation)",
       x = "AUC", y = NULL) + theme_proj + theme(axis.text.y = element_text(size = 7.5))
save_fig(p_auc, "fig_univariate_auc", w = 7.5, h = 7.5)

# Mean-block distributions by class (log scale: the variables are right-skewed)
long <- do.call(rbind, lapply(vars_mean, function(v)
  data.frame(variable = sub("_mean", "", v), value = Xtr[[v]], diagnosis = ytr)))
long$variable <- factor(long$variable, levels = feat)
p_box <- ggplot(long[long$value > 0, ], aes(diagnosis, value, fill = diagnosis)) +
  geom_boxplot(outlier.size = 0.7, width = 0.6) +
  facet_wrap(~ variable, scales = "free_y", nrow = 2) + scale_y_log10() +
  scale_fill_manual(values = col_diag, labels = lab_diag, name = NULL) +
  labs(title = "The typical nucleus (mean block) by diagnosis",
       subtitle = "Training set, log scale (zeros of concavity / concave points not shown)",
       x = NULL, y = NULL) + theme_proj + theme(axis.text.y = element_text(size = 7))
save_fig(p_box, "fig_boxplots_mean", w = 10, h = 5.5)
