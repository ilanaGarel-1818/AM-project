# =============================================================================
# 32_classification_reduced.R
# Classification after dimension reduction: the same eight classifiers, the
# same CV folds, on every reduced dataset defined in R/30_pipelines.R
# (blocks, core variables, PCA, robust PCA, principal variables).
# Then: how does performance change with the number of PCs?
# =============================================================================
source("R/00_setup.R")
source("R/30_pipelines.R")

reduced <- names(pipelines)[sapply(pipelines, `[[`, "stage") == "reduced"]
oof <- do.call(rbind, lapply(reduced, function(s) {
  t0 <- Sys.time(); o <- cv_pipeline(s)
  message(sprintf("%-9s done in %4.0f s", s, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  o
}))
saveRDS(oof, "models/oof_reduced.rds")
cv_red <- summarise_cv(oof)
save_tab(cv_red, "tab_cv_reduced")
print(cv_red[order(-cv_red$AUC), c("set", "method", "p", "AUC", "AUC_sd", "Recall", "Specificity")][1:15, ],
      row.names = FALSE, digits = 3)

# ---- Performance against the number of principal components --------------------
# For each fold the transformation and the PCA are fitted once (training part)
# and the classifiers use the first k = 1, ..., 15 components.
kmax <- 15; curve_methods <- c("lda", "qda", "logistic", "knn")
curve_oof <- do.call(rbind, lapply(cv_folds, function(f) {
  tr <- setdiff(seq_len(nrow(Xtr)), f$test)
  t1 <- yj_fit(Xtr[tr, ]); p1 <- pca_fit(t1$apply(Xtr[tr, ]), kmax)
  Str <- p1$apply(t1$apply(Xtr[tr, ])); Ste <- p1$apply(t1$apply(Xtr[f$test, ]))
  do.call(rbind, lapply(1:kmax, function(k) do.call(rbind, lapply(curve_methods, function(m) {
    cl <- classifiers[[m]]$fit(Str[, 1:k, drop = FALSE], ytr[tr])
    data.frame(set = paste0("k", k), method = m, rep = f$rep, fold = f$fold, row = f$test,
               y = ytr[f$test], prob = cl(Ste[, 1:k, drop = FALSE]), p = k, k_nn = NA, warn = FALSE)
  }))))
}))
curve <- summarise_cv(curve_oof)
curve$k <- as.integer(sub("k", "", curve$set))
save_tab(curve, "tab_cv_vs_number_of_pcs")
crit <- read.csv("tables/tab_pca_criteria.csv")
dc <- rbind(data.frame(k = curve$k, method = curve$method, value = curve$AUC, measure = "AUC"),
            data.frame(k = curve$k, method = curve$method, value = curve$Recall, measure = "Recall (threshold 0.5)"))
dc$method <- factor(dc$method, levels = curve_methods, labels = sapply(classifiers[curve_methods], `[[`, "label"))
p_c <- ggplot(dc, aes(k, value, colour = method)) + geom_line() + geom_point(size = 1.4) +
  geom_vline(xintercept = unique(crit$k), linetype = "dotted", colour = "grey40") +
  facet_wrap(~ measure, scales = "free_y") + scale_x_continuous(breaks = 1:kmax) +
  labs(title = "Cross-validated performance using the first k principal components",
       subtitle = "Dotted lines: k suggested by the variance criteria (elbow, 80%, eigenvalue > mean, 90%)",
       x = "Number of principal components (k)", y = NULL, colour = NULL) + theme_proj
save_fig(p_c, "fig_cv_vs_number_of_pcs", w = 10, h = 4.8)
