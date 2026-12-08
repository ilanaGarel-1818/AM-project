# =============================================================================
# 42_split_robustness.R
# How much do the test results depend on the particular 70/30 split?
# The complete procedure of the two chosen models (transformation, reduction,
# classifier, threshold from the chosen cost ratio) is repeated on 50 new
# stratified 70/30 splits of the 569 tumours. Each split gives its own test
# estimate. This describes the variability of the procedure; the reported
# result of the project remains the one of the official split (R/40).
# The models and the cost ratio (the same r for both) were chosen on the
# official training set and are kept fixed here.
# =============================================================================
source("R/00_setup.R")
source("R/30_pipelines.R")
fm <- readRDS("models/final_models.rds")
X_all <- wdbc[, -1]; y_all <- wdbc$diagnosis

res <- do.call(rbind, lapply(1:50, function(s) {
  set.seed(1000 + s)
  idx <- strat_split(y_all, p = 0.7)
  do.call(rbind, lapply(c("A", "B"), function(m) {
    f  <- fm$finals[[m]]
    pp <- pipelines[[f$set]]$fit(X_all[idx, ])
    cl <- classifiers[[f$method]]$fit(pp$apply(X_all[idx, ]), y_all[idx])
    p  <- cl(pp$apply(X_all[-idx, ]))
    pf <- perf(y_all[-idx], p, thr = 1 / (1 + fm$cost_ratio[[m]]))
    data.frame(split = s, model = m, t(pf[c("AUC", "Recall", "Specificity", "Precision", "Accuracy")]))
  }))
}))
save_tab(res, "tab_split_robustness_all")
summ <- do.call(rbind, lapply(split(res, res$model), function(d) {
  q <- function(x) sprintf("%.3f (%.3f-%.3f)", median(x), quantile(x, 0.05), quantile(x, 0.95))
  data.frame(model = d$model[1], AUC = q(d$AUC), Recall = q(d$Recall),
             Specificity = q(d$Specificity), Precision = q(d$Precision),
             splits_recall_below_0.90 = sum(d$Recall < 0.90))
}))
wide <- merge(res[res$model == "A", c("split", "AUC")], res[res$model == "B", c("split", "AUC")], by = "split")
summ$splits_AUC_B_at_least_A <- sum(wide$AUC.y >= wide$AUC.x)
print(summ, row.names = FALSE)
save_tab(summ, "tab_split_robustness_summary")

off <- read.csv("tables/tab_test_results.csv")
off <- off[off$cost_ratio == ifelse(off$model == "A", fm$cost_ratio[["A"]], fm$cost_ratio[["B"]]), ]
off_long <- rbind(data.frame(model = off$model, measure = "Recall", value = as.numeric(sub(" .*", "", off$Recall))),
                  data.frame(model = off$model, measure = "Specificity", value = as.numeric(sub(" .*", "", off$Specificity))),
                  data.frame(model = off$model, measure = "AUC", value = as.numeric(sub(" .*", "", off$AUC))))
long <- rbind(data.frame(model = res$model, measure = "AUC", value = res$AUC),
              data.frame(model = res$model, measure = "Recall", value = res$Recall),
              data.frame(model = res$model, measure = "Specificity", value = res$Specificity))
p <- ggplot(long, aes(model, value)) + geom_boxplot(width = 0.5, outlier.size = 0.8) +
  geom_jitter(width = 0.12, size = 0.8, alpha = 0.5, colour = "grey40") +
  geom_point(data = off_long, colour = "#C0392B", size = 3, shape = 18) +
  facet_wrap(~ measure, scales = "free_y") +
  labs(title = "Test performance over 50 random stratified 70/30 splits",
       subtitle = "Red diamond: official split. A = before, B = after dimension reduction (same cost ratio)",
       x = "Model", y = NULL) + theme_proj
save_fig(p, "fig_split_robustness", w = 9, h = 4.6)
