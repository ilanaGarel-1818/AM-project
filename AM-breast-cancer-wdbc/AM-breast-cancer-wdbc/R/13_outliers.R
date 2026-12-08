# =============================================================================
# 13_outliers.R
# Preliminary analysis (4/4): atypical tumours.
# Two complementary tools from the course (Ch. 3, outlier detection):
#   (a) Mahalanobis distances inside each class, classical vs robust (MCD);
#   (b) the ROBPCA outlier map (score distance vs orthogonal distance).
# Outliers are identified and discussed, not removed.
# =============================================================================
source("R/00_setup.R")
yj  <- readRDS("models/yj_train.rds")             # from R/12
Ztr <- yj$apply(Xtr)

# ---- 1. Classical vs robust Mahalanobis distances, inside each class ---------
# Two uses, not of equal weight:
#  - 24 core variables (the same as the chi-square Q-Q plots in R/12): a
#    DIAGNOSTIC of the tails. Far more tumours exceed the 97.5% cut-off than
#    normality predicts, so here the cut-off describes heavy tails and is not
#    used as an outlier rule.
#  - 8 core mean variables (the "typical nucleus"): few variables relative to
#    the class sizes, stable MCD; this gives the LIST of tumours to review,
#    together with the bad leverage points of the ROBPCA map (section 2).
# Classical mean and covariance are pulled towards atypical tumours, which can
# then hide themselves (masking); the MCD uses the 75% most concentrated ones.
maha <- function(vars) {
  cut <- qchisq(0.975, df = length(vars))
  do.call(rbind, lapply(c("M", "B"), function(k) {
    idx <- which(ytr == k); Zk <- Ztr[idx, vars]
    mcd <- covMcd(Zk, alpha = 0.75)
    d <- data.frame(row = idx, diagnosis = k,
                    d2_classical = mahal2(Zk, colMeans(Zk), cov(Zk)),
                    d2_robust    = mahal2(Zk, mcd$center, mcd$cov))
    d$flag_classical <- d$d2_classical > cut
    d$flag_robust    <- d$d2_robust > cut
    d
  }))
}
v8 <- paste0(feat_core, "_mean")
dd  <- maha(vars_core)              # 24 variables (main)
dd8 <- maha(v8)                     # 8 mean variables (complement)
summ_maha <- function(d, label) do.call(rbind, lapply(c("M", "B"), function(k) {
  x <- d[d$diagnosis == k, ]
  data.frame(variables = label, diagnosis = k, n = nrow(x), expected_if_normal = 0.025 * nrow(x),
             flagged_classical = sum(x$flag_classical), flagged_robust = sum(x$flag_robust),
             flagged_by_both = sum(x$flag_classical & x$flag_robust),
             robust_only = sum(!x$flag_classical & x$flag_robust))
}))
tab_maha <- rbind(summ_maha(dd, "24 core"), summ_maha(dd8, "8 core mean"))
print(tab_maha, row.names = FALSE)
save_tab(tab_maha, "tab_outliers_mahalanobis")

cut24 <- qchisq(0.975, df = length(vars_core))
p_dd <- ggplot(dd, aes(sqrt(d2_classical), sqrt(d2_robust), colour = diagnosis)) +
  geom_point(size = 1.2, alpha = 0.8) +
  geom_vline(xintercept = sqrt(cut24), linetype = "dashed") +
  geom_hline(yintercept = sqrt(cut24), linetype = "dashed") +
  geom_abline(colour = "grey60") +
  facet_wrap(~ diagnosis, labeller = as_labeller(lab_diag)) +
  scale_colour_manual(values = col_diag, guide = "none") +
  labs(title = "Distance-distance plot: classical vs robust (MCD) Mahalanobis distance",
       subtitle = "24 core variables (transformed), within each class; dashed lines: sqrt of chi-square(24) 97.5% quantile",
       x = "Classical distance", y = "Robust distance") + theme_proj
save_fig(p_dd, "fig_distance_distance", w = 9, h = 4.8)

# ---- 2. ROBPCA outlier map (Hubert, Rousseeuw and Vanden Branden, 2005) -------
# All 30 transformed variables. Number of components k chosen by ROBPCA's own
# rule: the robust eigenvalues must explain at least 80% of the robust total
# variance (the 80% criterion of Ch. 3, applied to the robust eigenvalues).
# For every tumour:
#   score distance (SD): Mahalanobis distance inside the k-dimensional PCA space
#   orthogonal distance (OD): distance from the tumour to that space
# Cut-offs: SD > sqrt(chi-square(k, 0.975)); OD^(2/3) approximately normal.
# Types: regular, good leverage (far along the main directions only),
# orthogonal outlier (does not follow the correlation structure), bad leverage
# (both). Fitted on all training tumours, without the labels.
rp  <- PcaHubert(Ztr, k = 0, kmax = 10, alpha = 0.75, scale = FALSE)
cat("ROBPCA: k =", rp@k, "components\n")
om  <- data.frame(row = seq_len(nrow(Ztr)), diagnosis = ytr, SD = rp@sd, OD = rp@od)
om$type <- with(om, ifelse(SD > rp@cutoff.sd & OD > rp@cutoff.od, "bad leverage",
                    ifelse(SD > rp@cutoff.sd, "good leverage",
                    ifelse(OD > rp@cutoff.od, "orthogonal outlier", "regular"))))
tab_om <- as.data.frame.matrix(table(om$type, om$diagnosis))
tab_om <- data.frame(type = rownames(tab_om), tab_om, k = rp@k, row.names = NULL)
print(tab_om, row.names = FALSE)
save_tab(tab_om, "tab_robpca_outlier_map")

lab_pts <- om[om$type == "bad leverage", ]
lab_pts <- lab_pts[order(-lab_pts$OD), ][seq_len(min(8, nrow(lab_pts))), ]
p_om <- ggplot(om, aes(SD, OD, colour = diagnosis)) + geom_point(size = 1.2, alpha = 0.8) +
  geom_vline(xintercept = rp@cutoff.sd, linetype = "dashed") +
  geom_hline(yintercept = rp@cutoff.od, linetype = "dashed") +
  geom_text_repel(data = lab_pts, aes(label = row), size = 3, show.legend = FALSE) +
  scale_colour_manual(values = col_diag, labels = lab_diag, name = NULL) +
  labs(title = sprintf("ROBPCA outlier map (training set, 30 transformed variables, k = %d)", rp@k),
       subtitle = "Top-right: bad leverage points; top-left: orthogonal outliers; bottom-right: good leverage",
       x = "Score distance", y = "Orthogonal distance") + theme_proj
save_fig(p_om, "fig_robpca_outlier_map", w = 7.5, h = 5.5)

# ---- 3. Who are the most atypical tumours? --------------------------------------
# Largest marginal deviations (robust z-scores on the transformed scale): which
# features make each of them atypical.
d24 <- setNames(dd[, c("row", "d2_classical", "d2_robust", "flag_classical", "flag_robust")],
                c("row", "d2_classical_24", "d2_robust_24", "flag_classical_24", "flag_robust_24"))
d8  <- setNames(dd8[, c("row", "diagnosis", "d2_classical", "d2_robust", "flag_classical", "flag_robust")],
                c("row", "diagnosis", "d2_classical_8", "d2_robust_8", "flag_classical_8", "flag_robust_8"))
out <- merge(merge(d8, d24, by = "row"), om[, c("row", "SD", "OD", "type")], by = "row")
out$patient_id <- id_tr[out$row]
# List of tumours to review: robust outlier on the 8 mean variables, or bad
# leverage point in the ROBPCA map
out$flag_review <- out$flag_robust_8 | out$type == "bad leverage"
cat("Tumours to review:", sum(out$flag_review), "(", sum(out$flag_review & out$diagnosis == "M"), "M,",
    sum(out$flag_review & out$diagnosis == "B"), "B )\n")
top <- out[order(-out$d2_robust_8), ][1:10, ]
top$most_extreme_features <- sapply(top$row, function(i) {
  z <- Ztr[i, ]; o <- order(-abs(z))[1:3]
  paste(sprintf("%s (%+.1f)", colnames(Ztr)[o], z[o]), collapse = "; ")
})
print(top[, c("row", "patient_id", "diagnosis", "d2_robust_8", "type", "most_extreme_features")], row.names = FALSE)
save_tab(out, "tab_outlier_flags_all")
save_tab(top, "tab_outliers_top10")
saveRDS(out, "models/outlier_flags_train.rds")
