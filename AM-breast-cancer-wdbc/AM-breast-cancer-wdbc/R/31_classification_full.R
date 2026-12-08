# =============================================================================
# 31_classification_full.R
# Classification with all 30 variables (before dimension reduction).
#   1. Box's M test: equal covariance matrices? (LDA vs QDA)
#   2. Fisher's linear discriminant: interpretation of the separating direction
#   3. Apparent error rate vs leave-one-out vs repeated 5-fold CV
#   4. The eight classifiers on the original and on the transformed variables
# =============================================================================
source("R/00_setup.R")
source("R/30_pipelines.R")
yj  <- readRDS("models/yj_train.rds")
Ztr <- yj$apply(Xtr)

# ---- 1. Box's M test (Johnson and Wichern, Sec. 6.6) ---------------------------
# H0: Sigma_M = Sigma_B. M = (n - g) ln|S_pooled| - sum (n_k - 1) ln|S_k|,
# with the chi-square approximation (1 - c1) M ~ chi2 with p(p+1)(g-1)/2 df.
# On the 24 core transformed variables (S must be non-singular). The test is
# very sensitive to non-normality and to large n, so it is read together with
# the class-wise correlation differences (R/11) and the CV results below.
box_m <- function(X, g) {
  g <- droplevels(g); k <- nlevels(g); p <- ncol(X); n <- as.numeric(table(g)); N <- sum(n)
  S  <- lapply(levels(g), function(l) cov(X[g == l, , drop = FALSE]))
  Sp <- Reduce(`+`, Map(function(s, ni) (ni - 1) * s, S, n)) / (N - k)
  M  <- (N - k) * as.numeric(determinant(Sp)$modulus) -
        sum((n - 1) * sapply(S, function(s) as.numeric(determinant(s)$modulus)))
  c1 <- (sum(1 / (n - 1)) - 1 / (N - k)) * (2 * p^2 + 3 * p - 1) / (6 * (p + 1) * (k - 1))
  stat <- M * (1 - c1); df <- p * (p + 1) * (k - 1) / 2
  data.frame(p = p, BoxM = M, chisq = stat, df = df, p_value = pchisq(stat, df, lower.tail = FALSE))
}
bm <- box_m(as.matrix(Ztr[, vars_core]), ytr)
print(bm, row.names = FALSE)
save_tab(bm, "tab_boxM", digits = 6)

# ---- 2. Fisher's linear discriminant ---------------------------------------------
# Fisher: find a such that the projected classes are as far apart as possible
# relative to their spread, max (a'(m_M - m_B))^2 / a' S_pooled a
#   -> a = S_pooled^-1 (m_M - m_B)   (same direction as LDA for two classes).
# Coefficients for standardised variables show the weight of each variable;
# with correlated variables they can be unstable, so the correlations between
# each variable and the discriminant score are reported as well.
# With two classes Fisher's method gives a single direction, the LDA one; its
# midpoint rule differs from LDA only in the cut-off (equal vs sample priors),
# so as a classifier it is LDA, and here it is used for interpretation.
Z24 <- as.matrix(Ztr[, vars_core])
nM <- sum(ytr == "M"); nB <- sum(ytr == "B")
mM <- colMeans(Z24[ytr == "M", ]); mB <- colMeans(Z24[ytr == "B", ])
Sp <- ((nM - 1) * cov(Z24[ytr == "M", ]) + (nB - 1) * cov(Z24[ytr == "B", ])) / (nM + nB - 2)
a  <- solve(Sp, mM - mB)
yF <- as.numeric(Z24 %*% a)
midpoint <- as.numeric(0.5 * t(mM + mB) %*% a)          # Fisher's rule: M if y > midpoint
fisher <- data.frame(variable = vars_core, coef_standardised = a * sqrt(diag(Sp)),
                     corr_with_score = as.numeric(cor(Z24, yF)))
fisher <- fisher[order(-abs(fisher$corr_with_score)), ]
print(head(fisher, 10), row.names = FALSE)
save_tab(fisher, "tab_fisher_discriminant")
p_f <- ggplot(data.frame(y = yF, diagnosis = ytr), aes(y, fill = diagnosis)) +
  geom_histogram(bins = 40, alpha = 0.75, position = "identity", colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = midpoint, linetype = "dashed") +
  scale_fill_manual(values = col_diag, labels = lab_diag, name = NULL) +
  labs(title = "Fisher's linear discriminant (24 core transformed variables, training set)",
       subtitle = sprintf("Dashed line: midpoint rule; apparent error %.1f%%",
                          100 * mean(ifelse(yF > midpoint, "M", "B") != ytr)),
       x = "Discriminant score  y = a'x", y = "Number of tumours") + theme_proj
save_fig(p_f, "fig_fisher_scores", w = 7.5, h = 4.6)

# ---- 3. Three estimates of the error of LDA and QDA (Johnson and Wichern, Sec. 11.4)
#   APER (apparent error): classify the same tumours used to fit -> optimistic.
#   Leave-one-out (Lachenbruch's holdout): fit without tumour i, classify i.
#   Repeated stratified 5-fold CV: the estimate used everywhere in the project.
err_compare <- function(set_name, method) {
  pipe <- pipelines[[set_name]]; fitc <- classifiers[[method]]$fit
  pp <- pipe$fit(Xtr); Z <- pp$apply(Xtr)
  aper <- mean(ifelse(fitc(Z, ytr)(Z) > 0.5, "M", "B") != ytr)
  loo <- mean(vapply(seq_len(nrow(Xtr)), function(i) {
    ppi <- pipe$fit(Xtr[-i, ]); f <- fitc(ppi$apply(Xtr[-i, ]), ytr[-i])
    ifelse(f(ppi$apply(Xtr[i, , drop = FALSE])) > 0.5, "M", "B") != ytr[i]
  }, logical(1)))
  data.frame(set = set_name, method = method, APER = aper, LOO = loo)
}
errs <- do.call(rbind, lapply(c("full", "full_yj"), function(s)
  do.call(rbind, lapply(c("lda", "qda"), function(m) err_compare(s, m)))))

# ---- 4. All classifiers, repeated 5-fold CV ----------------------------------------
oof <- rbind(cv_pipeline("full"), cv_pipeline("full_yj"))
saveRDS(oof, "models/oof_full.rds")
cv_full <- summarise_cv(oof)
save_tab(cv_full, "tab_cv_full")
print(cv_full[, c("set", "method", "AUC", "AUC_sd", "Recall", "Specificity", "Accuracy", "folds_with_warnings")],
      row.names = FALSE, digits = 3)

cv_err <- cv_full[cv_full$method %in% c("lda", "qda"), c("set", "method", "Accuracy")]
errs <- merge(errs, transform(cv_err, CV_5x10 = 1 - Accuracy)[, c("set", "method", "CV_5x10")])
print(errs, row.names = FALSE)
save_tab(errs, "tab_error_aper_loo_cv")

# ---- 5. k-NN: which k? ------------------------------------------------------------
# Leave-one-out error over k on the whole transformed training set (the curve
# behind the choice made automatically inside every fit), and the k chosen in
# the 50 CV fits.
Zs <- scale(Ztr)
knn_curve <- data.frame(k = knn_grid,
                        loo_error = sapply(knn_grid, function(k) mean(knn.cv(Zs, ytr, k = k) != ytr)))
save_tab(knn_curve, "tab_knn_loo_curve")
p_k <- ggplot(knn_curve, aes(k, 100 * loo_error)) + geom_line() + geom_point() +
  scale_x_continuous(breaks = knn_grid) +
  labs(title = "k-NN: leave-one-out error vs number of neighbours",
       subtitle = "30 transformed and standardised variables, training set",
       x = "k", y = "Leave-one-out error (%)") + theme_proj
save_fig(p_k, "fig_knn_k", w = 7, h = 4.3)
kk <- unique(oof[oof$method == "knn", c("set", "rep", "fold", "k_nn")])
k_chosen <- as.data.frame(table(set = kk$set, k = kk$k_nn))
k_chosen <- k_chosen[k_chosen$Freq > 0, ]
names(k_chosen)[3] <- "folds"
save_tab(k_chosen, "tab_knn_k_chosen")
