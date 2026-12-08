# =============================================================================
# 12_normality_transformation.R
# Preliminary analysis (3/4): shape of the distributions.
# LDA, QDA, Gaussian Naive Bayes and the chi-square cut-offs used for outliers
# all assume (multivariate) normality within each class, so we check it, and
# test whether a transformation brings the data closer to it.
# =============================================================================
source("R/00_setup.R")
source("R/30_pipelines.R")          # yj_fit()

# ---- 1. Transformation fitted on the training set ------------------------------
# Power transformations are not invariant to location and scale, so each
# variable is first standardised robustly (median and a MAD-type scale), as
# recommended by Raymaekers and Rousseeuw (2024). After that about half of the
# values are negative, which rules out Box-Cox (J&W Sec. 4.8, x > 0 only) and
# leads to the Yeo-Johnson family, which accepts any real value. Lambda is
# estimated robustly, so a few extreme tumours do not decide it. The zeros of
# concavity and concave points become the lowest standardised values and stay
# next to the smallest non-zero values (no isolated cluster, unlike log(x + c)).
yj  <- yj_fit(Xtr)
Ztr <- as.data.frame(yj$apply(Xtr))

shape <- data.frame(variable = names(Xtr), block = block_of(names(Xtr)),
                    lambda = yj$lambda,
                    skew_raw = sapply(Xtr, skewness), skew_yj = sapply(Ztr, skewness))
# Shapiro-Wilk test of univariate normality inside each class (alpha = 0.05)
sw <- function(x) shapiro.test(x)$p.value
shape$SW_p_raw_M <- sapply(Xtr, function(x) sw(x[ytr == "M"]))
shape$SW_p_raw_B <- sapply(Xtr, function(x) sw(x[ytr == "B"]))
shape$SW_p_yj_M  <- sapply(Ztr, function(x) sw(x[ytr == "M"]))
shape$SW_p_yj_B  <- sapply(Ztr, function(x) sw(x[ytr == "B"]))
save_tab(shape, "tab_shape_transformation")

summ <- data.frame(
  scale = c("original", "Yeo-Johnson"),
  variables_abs_skew_above_1 = c(sum(abs(shape$skew_raw) > 1), sum(abs(shape$skew_yj) > 1)),
  max_abs_skew = c(max(abs(shape$skew_raw)), max(abs(shape$skew_yj))),
  SW_rejected_M = c(sum(shape$SW_p_raw_M < 0.05), sum(shape$SW_p_yj_M < 0.05)),
  SW_rejected_B = c(sum(shape$SW_p_raw_B < 0.05), sum(shape$SW_p_yj_B < 0.05)))
print(summ, row.names = FALSE)
save_tab(summ, "tab_shape_summary")

# Checks behind the choice of Yeo-Johnson (numbers quoted in the report):
# share of values below zero after robust standardisation (median, MAD);
# range of lambda if the transformation were fitted without standardising;
# where the zeros of the concavity variables end up after the transformation.
S  <- sapply(Xtr, function(x) (x - median(x)) / mad(x))
tf_raw <- suppressMessages(suppressWarnings(
  transfo(as.matrix(Xtr), type = "YJ", robust = TRUE, standardize = FALSE,
          checkPars = list(silent = TRUE))))
zero_vars <- names(Xtr)[sapply(Xtr, function(x) any(x == 0))]
yj_checks <- data.frame(
  check = c("share of standardised values below 0",
            "min lambda without standardisation", "max lambda without standardisation",
            paste0(zero_vars, ": value of the zeros"),
            paste0(zero_vars, ": smallest non-zero value")),
  value = round(c(mean(S < 0), range(tf_raw$lambdahats),
                  sapply(zero_vars, function(v) max(Ztr[[v]][Xtr[[v]] == 0])),
                  sapply(zero_vars, function(v) min(Ztr[[v]][Xtr[[v]] > 0]))), 3))
print(yj_checks, row.names = FALSE)
save_tab(yj_checks, "tab_yj_checks")

# Four representative variables before and after
ex <- c("area_mean", "concavity_mean", "area_se", "fractal_dimension_se")
dh <- rbind(
  do.call(rbind, lapply(ex, function(v) data.frame(variable = v, scale = "Original", value = Xtr[[v]], diagnosis = ytr))),
  do.call(rbind, lapply(ex, function(v) data.frame(variable = v, scale = "Yeo-Johnson", value = Ztr[[v]], diagnosis = ytr))))
dh$panel <- factor(paste(dh$variable, "|", dh$scale),
                   levels = as.vector(t(outer(ex, c("Original", "Yeo-Johnson"), paste, sep = " | "))))
p_tr <- ggplot(dh, aes(value, fill = diagnosis)) +
  geom_histogram(bins = 30, alpha = 0.7, position = "identity", colour = "white", linewidth = 0.1) +
  facet_wrap(~ panel, scales = "free", ncol = 2) +
  scale_fill_manual(values = col_diag, labels = lab_diag, name = NULL) +
  labs(title = "Robust Yeo-Johnson transformation (parameters estimated on the training set)",
       subtitle = "Left: original scale | right: transformed (robustly standardised) scale",
       x = NULL, y = "Count") + theme_proj
save_fig(p_tr, "fig_transformation_examples", w = 8.5, h = 9)

# ---- 2. Multivariate normality inside each class: chi-square Q-Q plots --------
# If X ~ N_p(mu, Sigma), the squared Mahalanobis distance d^2 = (x - mu)' Sigma^-1 (x - mu)
# follows a chi-square with p degrees of freedom. Ordered d^2 values plotted
# against chi-square quantiles should lie on the line y = x (Johnson and
# Wichern, Sec. 4.6). We use the 24 "core" variables: with perimeter and area
# included the covariance matrix is almost singular (R/11).
qq_data <- function(X, label) {
  do.call(rbind, lapply(c("M", "B"), function(k) {
    Xk <- as.matrix(X[ytr == k, vars_core]); n <- nrow(Xk)
    d2 <- sort(mahal2(Xk, colMeans(Xk), cov(Xk)))
    q  <- qchisq((seq_len(n) - 0.5) / n, df = ncol(Xk))
    data.frame(scale = label, diagnosis = k, d2 = d2, q = q,
               r_qq = cor(d2, q), above_975 = sum(d2 > qchisq(0.975, ncol(Xk))), n = n)
  }))
}
qq <- rbind(qq_data(Xtr, "Original"), qq_data(Ztr, "Yeo-Johnson"))
qq_summ <- unique(qq[, c("scale", "diagnosis", "r_qq", "above_975", "n")])
qq_summ$expected_above_975 <- 0.025 * qq_summ$n
print(qq_summ, row.names = FALSE)
save_tab(qq_summ, "tab_chisq_qq_summary")

qq$panel <- paste0(qq$scale, " | ", lab_diag[qq$diagnosis])
p_qq <- ggplot(qq, aes(q, d2, colour = diagnosis)) + geom_point(size = 0.9) +
  geom_abline(linetype = "dashed") + facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = col_diag, labels = lab_diag, guide = "none") +
  labs(title = "Chi-square Q-Q plots of squared Mahalanobis distances, by class",
       subtitle = "24 core variables; points on the dashed line = consistent with multivariate normality",
       x = expression(chi[24]^2 ~ "quantile"), y = expression("Ordered" ~ d^2)) + theme_proj
save_fig(p_qq, "fig_chisq_qq_by_class", w = 8, h = 7)

saveRDS(yj, "models/yj_train.rds")
