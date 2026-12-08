# =============================================================================
# 20_pca.R
# Dimension reduction (1/3): principal component analysis.
# PCA on the correlation matrix of the transformed training data: the
# variables have very different units (area ~ 10^3, smoothness ~ 10^-1), so
# without standardisation area would dominate every component.
# =============================================================================
source("R/00_setup.R")
source("R/30_pipelines.R")                         # pca_fit(), robpca_fit()
yj  <- readRDS("models/yj_train.rds")
Ztr <- yj$apply(Xtr)
pca <- pca_fit(Ztr, 30)
lam <- pca$eigenvalues
S   <- pca$apply(Ztr)                              # scores of the 399 training tumours

# ---- 1. How many components? ------------------------------------------------------
# Course criteria: (i) cumulative proportion of variance (80%, also 90%),
# (ii) eigenvalue above the mean eigenvalue (= 1 for a correlation
# matrix), (iii) elbow of the scree plot. They need not agree.
lam_raw <- eigen(cor(Xtr), symmetric = TRUE)$values
tab_eig <- data.frame(PC = 1:30, eigenvalue = lam, prop = lam / 30, cum_prop = cumsum(lam) / 30,
                      eigenvalue_original_scale = lam_raw, cum_prop_original_scale = cumsum(lam_raw) / 30)
save_tab(tab_eig, "tab_pca_eigenvalues")
crit <- data.frame(criterion = c("Elbow of the scree plot", "80% of total variance",
                                 "Eigenvalue above the mean (= 1)", "90% of total variance"),
                   k = c(3, which(cumsum(lam) / 30 >= 0.80)[1], sum(lam > 1),
                         which(cumsum(lam) / 30 >= 0.90)[1]))
crit$cum_variance <- cumsum(lam)[crit$k] / 30
print(crit, row.names = FALSE)
save_tab(crit, "tab_pca_criteria")

d_scree <- data.frame(PC = 1:15, eigenvalue = lam[1:15], cum = 100 * cumsum(lam)[1:15] / 30)
p_scree <- ggplot(d_scree, aes(PC, eigenvalue)) + geom_line() + geom_point(size = 2) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_text(aes(label = sprintf("%.0f%%", cum)), vjust = -0.9, size = 2.8, colour = "grey30") +
  annotate("text", x = 14, y = 1.6, label = "mean eigenvalue = 1", size = 3, colour = "grey30") +
  scale_x_continuous(breaks = 1:15) +
  labs(title = "Scree plot (correlation matrix, transformed training data)",
       subtitle = "Labels: cumulative % of the total variance",
       x = "Principal component", y = "Eigenvalue") + theme_proj
save_fig(p_scree, "fig_pca_scree", w = 7.5, h = 4.8)

# ---- 2. Interpretation: loadings and correlations with the variables --------
# Two strategies (course notes): large loadings in absolute value, and
# correlations between each PC and each variable; same signs = "index" of the
# variables, opposite signs = "contrast".
K <- 6
L <- pca$loadings[, 1:K]
Cr <- cor(Ztr, S[, 1:K]); colnames(Cr) <- paste0("PC", 1:K)
save_tab(data.frame(variable = rownames(L), L), "tab_pca_loadings")
save_tab(data.frame(variable = rownames(Cr), Cr), "tab_pca_correlations")
interp <- do.call(rbind, lapply(1:K, function(j) {
  o <- order(-abs(Cr[, j]))[1:6]
  data.frame(PC = j, variance_pct = 100 * lam[j] / 30,
             top_correlated = paste(sprintf("%s (%+.2f)", rownames(Cr)[o], Cr[o, j]), collapse = "; "),
             AUC = auc_of(S[, j]))
}))
print(interp, row.names = FALSE)
save_tab(interp, "tab_pca_interpretation")

dL <- data.frame(variable = factor(rep(rownames(Cr), K), levels = rev(rownames(Cr))),
                 PC = rep(colnames(Cr), each = 30), r = as.vector(Cr))
p_load <- ggplot(dL, aes(PC, variable, fill = r)) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(abs(r) >= 0.5, sprintf("%.2f", r), "")), size = 2.5) +
  scale_fill_gradient2(low = "#2471A3", mid = "white", high = "#C0392B", limits = c(-1, 1)) +
  labs(title = "Correlation between each principal component and each variable",
       subtitle = "Values shown when |r| >= 0.5", x = NULL, y = NULL, fill = "r") +
  theme_proj + theme(axis.text.y = element_text(size = 7), legend.position = "right")
save_fig(p_load, "fig_pca_correlations", w = 6.5, h = 8)

# ---- 3. Variance is not separation -------------------------------------------------
# PCA does not use the diagnosis: a component with a lot of variance need not
# separate the classes, and a small one may still help.
d_va <- data.frame(PC = 1:10, variance = 100 * lam[1:10] / 30,
                   AUC = sapply(1:10, function(j) { a <- auc_of(S[, j]); max(a, 1 - a) }))
save_tab(d_va, "tab_pca_variance_vs_auc")
p_va <- ggplot(d_va, aes(variance, AUC, label = paste0("PC", PC))) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
  geom_point(size = 2.5, colour = "#34495E") + geom_text_repel(size = 3.2) +
  labs(title = "Explained variance vs class separation of each component",
       subtitle = "AUC of each PC score on its own (training set)",
       x = "% of total variance", y = "AUC") + theme_proj
save_fig(p_va, "fig_pca_variance_vs_auc", w = 6.5, h = 4.8)

# ---- 4. Biplot of PC1 and PC2 --------------------------------------------------------
sc  <- data.frame(PC1 = S[, 1], PC2 = S[, 2], diagnosis = ytr)
top <- order(-(Cr[, 1]^2 + Cr[, 2]^2))[1:10]
arr <- data.frame(var = rownames(Cr)[top], x = Cr[top, 1], y = Cr[top, 2])
mult <- 0.9 * max(abs(sc$PC1), abs(sc$PC2)) / max(sqrt(arr$x^2 + arr$y^2))
p_bi <- ggplot(sc, aes(PC1, PC2)) +
  geom_point(aes(colour = diagnosis), size = 1.2, alpha = 0.7) +
  geom_segment(data = arr, aes(x = 0, y = 0, xend = mult * x, yend = mult * y),
               arrow = arrow(length = unit(0.15, "cm")), colour = "grey25") +
  geom_text_repel(data = arr, aes(x = mult * x, y = mult * y, label = var), size = 2.8, colour = "grey15") +
  scale_colour_manual(values = col_diag, labels = lab_diag, name = NULL) +
  labs(title = "Biplot: first two principal components",
       subtitle = sprintf("PC1 %.1f%% and PC2 %.1f%% of the variance; arrows = 10 variables most correlated with PC1-PC2",
                          100 * lam[1] / 30, 100 * lam[2] / 30),
       x = "PC1", y = "PC2") + theme_proj
save_fig(p_bi, "fig_pca_biplot", w = 8, h = 6.5)

# ---- 5. Classical vs robust PCA ------------------------------------------------------
# If a few atypical tumours were driving the classical components, ROBPCA would
# find different directions. |cosine| between matching loading vectors close
# to 1 means the same direction.
rp <- robpca_fit(Ztr, 7)
cosines <- data.frame(component = 1:7,
                      abs_cosine = abs(colSums(pca$loadings[, 1:7] * rp$loadings[, 1:7])),
                      classical_eigenvalue = lam[1:7], robust_eigenvalue = rp$eigenvalues[1:7])
print(cosines, row.names = FALSE)
save_tab(cosines, "tab_pca_classical_vs_robust")
