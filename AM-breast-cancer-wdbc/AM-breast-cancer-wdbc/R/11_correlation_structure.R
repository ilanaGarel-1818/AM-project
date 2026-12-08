# =============================================================================
# 11_correlation_structure.R
# Preliminary analysis (2/4): how the 30 variables are related. Strong
# redundancy is the main reason for the dimension reduction step, and
# differences between the correlation structure of the two classes are the
# first hint about LDA (common covariance) versus QDA (one per class).
# =============================================================================
source("R/00_setup.R")

R <- cor(Xtr)

# ---- 1. Correlation heatmap ----------------------------------------------------
ord <- c(vars_mean, vars_se, vars_worst)
dR  <- data.frame(v1 = factor(rep(ord, times = 30), levels = ord),
                  v2 = factor(rep(ord, each = 30), levels = rev(ord)),
                  r  = as.vector(R[ord, ord]))
p_cor <- ggplot(dR, aes(v1, v2, fill = r)) + geom_tile() +
  scale_fill_gradient2(low = "#2471A3", mid = "white", high = "#C0392B", limits = c(-1, 1)) +
  geom_vline(xintercept = c(10.5, 20.5), colour = "grey30") +
  geom_hline(yintercept = c(10.5, 20.5), colour = "grey30") +
  labs(title = "Correlation matrix of the 30 variables (training set)",
       subtitle = "Blocks: mean | standard error | worst", x = NULL, y = NULL, fill = "r") +
  theme_proj + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5),
                     axis.text.y = element_text(size = 6.5), legend.position = "right")
save_fig(p_cor, "fig_correlation_matrix", w = 8.5, h = 7.5)

# ---- 2. Strongly correlated pairs -------------------------------------------------
ut <- which(upper.tri(R), arr.ind = TRUE)
pairs <- data.frame(var1 = rownames(R)[ut[, 1]], var2 = colnames(R)[ut[, 2]], r = R[ut])
pairs <- pairs[order(-abs(pairs$r)), ]
pairs_high <- pairs[abs(pairs$r) > 0.9, ]
cat("Pairs with |r| > 0.9:", nrow(pairs_high), "\n"); print(head(pairs_high, 10), row.names = FALSE)
save_tab(pairs_high, "tab_pairs_r_above_0.9")

# ---- 3. Near-singularity of the correlation matrix (spectral decomposition) -----
# If some variables are (almost) linear combinations of others, the smallest
# eigenvalues of R are close to zero, det(R) is close to zero and R^-1 (used by
# LDA, QDA and Mahalanobis distances) becomes unstable. The eigenvector of the
# smallest eigenvalue shows WHICH variables form the near-linear relation.
spec_info <- function(Rm, label) {
  e <- eigen(Rm, symmetric = TRUE)
  data.frame(variables = label, p = ncol(Rm),
             largest_eigenvalue = e$values[1], smallest_eigenvalue = tail(e$values, 1),
             condition_number = sqrt(e$values[1] / tail(e$values, 1)),
             log10_det_R = as.numeric(determinant(Rm)$modulus) / log(10),
             eigenvalues_below_0.01 = sum(e$values < 0.01))
}
tab_spec <- rbind(spec_info(R, "all 30"), spec_info(R[vars_core, vars_core], "24 (no perimeter, area)"))
print(tab_spec, row.names = FALSE)
save_tab(tab_spec, "tab_spectral_redundancy", digits = 6)

e <- eigen(R, symmetric = TRUE)
last <- data.frame(variable = rownames(R), loading_smallest = e$vectors[, 30],
                   loading_2nd_smallest = e$vectors[, 29])
last <- last[order(-abs(last$loading_smallest)), ]
cat("Variables in the near-linear relation (smallest eigenvalue):\n"); print(head(last, 6), row.names = FALSE)
save_tab(last, "tab_smallest_eigenvectors")

# Variance inflation factors: VIF_j = j-th diagonal element of R^-1
# (= 1 / (1 - R^2_j), R^2_j from regressing variable j on all others).
vif <- data.frame(variable = rownames(R), VIF_all30 = diag(solve(R)))
vif$VIF_core24 <- NA
vif$VIF_core24[match(vars_core, vif$variable)] <- diag(solve(R[vars_core, vars_core]))
vif <- vif[order(-vif$VIF_all30), ]
save_tab(vif, "tab_vif", digits = 1)

# ---- 4. Is the correlation structure the same in both classes? ----------------
RM <- cor(Xtr[ytr == "M", ord]); RB <- cor(Xtr[ytr == "B", ord])
dD <- data.frame(v1 = factor(rep(ord, times = 30), levels = ord),
                 v2 = factor(rep(ord, each = 30), levels = rev(ord)),
                 diff = as.vector(RM - RB))
p_diff <- ggplot(dD, aes(v1, v2, fill = diff)) + geom_tile() +
  scale_fill_gradient2(low = "#2471A3", mid = "white", high = "#C0392B", limits = c(-1.2, 1.2)) +
  geom_vline(xintercept = c(10.5, 20.5), colour = "grey30") +
  geom_hline(yintercept = c(10.5, 20.5), colour = "grey30") +
  labs(title = "Correlation in malignant minus correlation in benign tumours",
       subtitle = "Large differences contradict the common-covariance assumption of LDA",
       x = NULL, y = NULL, fill = expression(r[M] - r[B])) +
  theme_proj + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5),
                     axis.text.y = element_text(size = 6.5), legend.position = "right")
save_fig(p_diff, "fig_correlation_difference_by_class", w = 8.5, h = 7.5)
d_ut <- (RM - RB)[upper.tri(RM)]
cat("Correlation differences M - B: median |diff| =", round(median(abs(d_ut)), 3),
    "| pairs with |diff| > 0.3:", sum(abs(d_ut) > 0.3), "of", length(d_ut), "\n")
save_tab(data.frame(median_abs_diff = median(abs(d_ut)), pairs_abs_diff_above_0.3 = sum(abs(d_ut) > 0.3),
                    pairs_total = length(d_ut)), "tab_correlation_difference_summary")
