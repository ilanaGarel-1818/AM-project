# =============================================================================
# 21_cca.R
# Dimension reduction (2/3): canonical correlation analysis between blocks.
# Every feature is measured three times (mean, standard error, worst). CCA
# answers: how much of one summary can be predicted, linearly, from another?
#   (a) mean  vs  se    : does the typical nucleus tell how heterogeneous the
#                         nuclei of the same sample are?
#   (b) mean  vs  worst : are the most extreme nuclei just a rescaled version of
#                         the typical one?
#   (c) all variables vs the diagnosis (0/1): CCA with a group indicator is
#       discriminant analysis (Fisher's direction), linking both chapters.
# 8 core features per block (perimeter and area removed: functions of radius;
# CCA also needs non-singular within-block covariance matrices), transformed.
# =============================================================================
source("R/00_setup.R")
yj  <- readRDS("models/yj_train.rds")
Ztr <- as.data.frame(yj$apply(Xtr))
n   <- nrow(Ztr)

cca <- function(A, B) {
  A <- scale(as.matrix(A)); B <- scale(as.matrix(B))
  cc <- cancor(A, B, xcenter = FALSE, ycenter = FALSE)
  r  <- cc$cor; p <- ncol(A); q <- ncol(B); m <- length(r)
  # Bartlett's sequential chi-square test, H0(k): rho_k = ... = rho_m = 0
  bart <- do.call(rbind, lapply(seq_len(m), function(k) {
    stat <- -(n - 1 - (p + q + 1) / 2) * sum(log(1 - r[k:m]^2))
    df <- (p - k + 1) * (q - k + 1)
    data.frame(k = k, rho = r[k], rho2_share = r[k]^2 / sum(r^2),
               chisq = stat, df = df, p_value = pchisq(stat, df, lower.tail = FALSE))
  }))
  U <- A %*% cc$xcoef[, 1:m]; V <- B %*% cc$ycoef[, 1:m]
  # standardised coefficients (unit-variance canonical variates) and structure
  # correlations (correlation of each variable with its canonical variate)
  sa <- cc$xcoef[, 1:m] * sqrt(n - 1); sb <- cc$ycoef[, 1:m] * sqrt(n - 1)
  # redundancy: share of the variance of B explained by the canonical variates
  # of A (cumulative), and vice versa
  redund_B <- cumsum(colMeans(cor(B, U)^2)); redund_A <- cumsum(colMeans(cor(A, V)^2))
  list(bart = bart, coefA = sa, coefB = sb, strA = cor(A, U), strB = cor(B, V),
       U = U, V = V, redund_B_from_A = redund_B, redund_A_from_B = redund_A)
}

block <- function(b) Ztr[, paste0(feat_core, "_", b)]
res <- list(mean_se = cca(block("mean"), block("se")),
            mean_worst = cca(block("mean"), block("worst")))

tab_cc <- do.call(rbind, lapply(names(res), function(nm)
  data.frame(pair = nm, res[[nm]]$bart,
             redundancy_second_block = res[[nm]]$redund_B_from_A)))
print(tab_cc[, c("pair", "k", "rho", "rho2_share", "chisq", "df", "p_value", "redundancy_second_block")], row.names = FALSE)
save_tab(tab_cc, "tab_cca_tests", digits = 6)

str_tab <- function(nm, j = 1:2) {
  r <- res[[nm]]
  rbind(data.frame(pair = nm, block = "first", variable = rownames(r$strA), round(r$strA[, j], 3)),
        data.frame(pair = nm, block = "second", variable = rownames(r$strB), round(r$strB[, j], 3)))
}
tab_str <- rbind(str_tab("mean_se"), str_tab("mean_worst"))
names(tab_str)[4:5] <- c("structure_corr_1", "structure_corr_2")
save_tab(tab_str, "tab_cca_structure_correlations")
print(tab_str[tab_str$pair == "mean_se", ], row.names = FALSE)

# The first canonical pair of (mean, se): canonical variates by class
d1 <- data.frame(U1 = res$mean_se$U[, 1], V1 = res$mean_se$V[, 1], diagnosis = ytr)
p_cc <- ggplot(d1, aes(U1, V1, colour = diagnosis)) + geom_point(size = 1.2, alpha = 0.75) +
  scale_colour_manual(values = col_diag, labels = lab_diag, name = NULL) +
  labs(title = sprintf("First canonical pair: mean block vs standard-error block (r = %.3f)",
                       res$mean_se$bart$rho[1]),
       subtitle = "Linear combinations of the 8 core features of each block (training set)",
       x = "U1 (mean block)", y = "V1 (standard-error block)") + theme_proj
save_fig(p_cc, "fig_cca_mean_se", w = 6.5, h = 5.2)

# ---- (c) CCA with the class indicator = Fisher's discriminant direction ------
# With one indicator variable there is one canonical correlation, and the
# canonical coefficient vector is proportional to S_pooled^-1 (mean_M - mean_B).
X24 <- as.matrix(Ztr[, vars_core]); dM <- as.numeric(ytr == "M")
ccy <- cancor(X24, dM)
a_cca <- ccy$xcoef[, 1]
nM <- sum(dM); nB <- n - nM
Sp <- ((nM - 1) * cov(X24[dM == 1, ]) + (nB - 1) * cov(X24[dM == 0, ])) / (n - 2)
a_fisher <- solve(Sp, colMeans(X24[dM == 1, ]) - colMeans(X24[dM == 0, ]))
D2 <- as.numeric(t(colMeans(X24[dM == 1, ]) - colMeans(X24[dM == 0, ])) %*% a_fisher)
link <- data.frame(canonical_correlation = ccy$cor[1],
                   abs_cosine_cca_vs_fisher = abs(sum(a_cca * a_fisher)) / sqrt(sum(a_cca^2) * sum(a_fisher^2)),
                   mahalanobis_D2_between_classes = D2)
print(link, row.names = FALSE)
save_tab(link, "tab_cca_class_indicator", digits = 6)
