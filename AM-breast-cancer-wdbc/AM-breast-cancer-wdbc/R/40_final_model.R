# =============================================================================
# 40_final_model.R
# 1. Compare every (dataset, classifier) pair on the cross-validation results
# 2. Choose, with CV only, one model before and one after dimension reduction
# 3. Choose the decision threshold from misclassification costs (ECM rule)
# 4. Evaluate the two chosen models ONCE on the test set
# =============================================================================
source("R/00_setup.R")
source("R/30_pipelines.R")

cv <- rbind(read.csv("tables/tab_cv_full.csv"), read.csv("tables/tab_cv_reduced.csv"))
cv$stage <- ifelse(cv$set %in% c("full", "full_yj"), "all variables", "reduced")
save_tab(cv[order(-cv$AUC), ], "tab_cv_all_models")

# ---- 1. Overview -------------------------------------------------------------------
set_order <- names(pipelines)
cv$set_f    <- factor(cv$set, levels = rev(set_order))
cv$method_f <- factor(cv$method, levels = names(classifiers),
                      labels = sapply(classifiers, `[[`, "label"))
heat <- function(col, title, high, lims) {
  ggplot(cv, aes(method_f, set_f, fill = .data[[col]])) + geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.3f", .data[[col]])), size = 2.6) +
    scale_fill_gradient(low = "white", high = high, limits = lims, oob = scales::squish) +
    labs(title = title, subtitle = "Stratified 5-fold CV repeated 10 times on the 399 training tumours (same folds for all)",
         x = NULL, y = NULL, fill = NULL) +
    theme_proj + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "right")
}
save_fig(heat("AUC", "Cross-validated AUC", "#1F618D", c(0.90, 1)), "fig_cv_heatmap_auc", w = 9.5, h = 6.5)
save_fig(heat("Recall", "Cross-validated recall (malignant detected), Bayes rule with equal costs",
              "#922B21", c(0.75, 1)), "fig_cv_heatmap_recall", w = 9.5, h = 6.5)

# ---- 2. Model choice (cross-validation only) -----------------------------------------
# Within each stage: highest mean CV AUC; models whose AUC is within one SD
# (over the 10 repetitions) of the best are treated as equivalent. This sd
# measures only how much the result changes with the partition of the same 399
# tumours, not the uncertainty of the estimate, so the rule is close to taking
# the maximum; the table of tolerances below shows how the choice would change
# with a wider, fixed tolerance.
# Among equivalent models: fewer variables, then the simpler classifier, then
# classical before robust preprocessing (simpler to explain), then higher AUC.
choose <- function(d, tol = NULL) {
  best <- d[which.max(d$AUC), ]
  if (is.null(tol)) tol <- best$AUC_sd
  eq <- d[d$AUC >= best$AUC - tol, ]
  eq <- eq[order(eq$p, match(eq$method, simplicity), grepl("^rob", eq$set), -eq$AUC), ]
  list(choice = eq[1, ], equivalent = eq)
}
chA <- choose(cv[cv$stage == "all variables", ])
chB <- choose(cv[cv$stage == "reduced", ])
final <- rbind(data.frame(model = "A (all variables)", chA$choice),
               data.frame(model = "B (after reduction)", chB$choice))
print(final[, c("model", "set", "method", "p", "AUC", "AUC_sd", "Recall", "Specificity")], row.names = FALSE)
keep <- setdiff(names(cv), c("set_f", "method_f"))
save_tab(rbind(data.frame(model = "A", chA$equivalent[, keep]), data.frame(model = "B", chB$equivalent[, keep])),
         "tab_equivalent_models")
save_tab(final[, setdiff(names(final), c("set_f", "method_f"))], "tab_chosen_models")

# Sensitivity of the choice to the tolerance
tol_tab <- do.call(rbind, lapply(list("1 sd", 0.002, 0.005, 0.01), function(t) {
  tt <- if (is.character(t)) NULL else t
  a <- choose(cv[cv$stage == "all variables", ], tt)$choice; b <- choose(cv[cv$stage == "reduced", ], tt)$choice
  data.frame(tolerance = as.character(t), A_set = a$set, A_method = a$method, A_AUC = a$AUC,
             B_set = b$set, B_method = b$method, B_AUC = b$AUC)
}))
print(tol_tab, row.names = FALSE)
save_tab(tol_tab, "tab_choice_vs_tolerance")

# A vs B repetition by repetition (same folds). The 10 repetitions reuse the
# same 399 tumours, so this shows consistency over partitions, not a test.
oof <- rbind(readRDS("models/oof_full.rds"), readRDS("models/oof_reduced.rds"))
get_oof <- function(s, m) oof[oof$set == s & oof$method == m, ]
oA <- get_oof(chA$choice$set, chA$choice$method); oB <- get_oof(chB$choice$set, chB$choice$method)
aucA <- sapply(split(oA, oA$rep), function(r) perf(r$y, r$prob)[["AUC"]])
aucB <- sapply(split(oB, oB$rep), function(r) perf(r$y, r$prob)[["AUC"]])
paired <- data.frame(mean_AUC_A = mean(aucA), mean_AUC_B = mean(aucB), mean_diff_B_minus_A = mean(aucB - aucA),
                     repetitions_B_better = sum(aucB > aucA), repetitions = length(aucA))
print(paired, row.names = FALSE)
save_tab(paired, "tab_paired_A_vs_B", digits = 5)

# ---- 3. Costs and threshold: the minimum expected cost of misclassification rule
# Course (Ch. 5): assign x to M when  p_M f_M(x) c(B|M) >= p_B f_B(x) c(M|B),
# i.e. when P(M | x) >= c(M|B) / (c(M|B) + c(B|M)) = 1 / (1 + r),
# with r = c(B|M) / c(M|B) = cost of missing a cancer / cost of a false alarm.
# r = 1 is the minimum total probability of misclassification rule (0.5).
# The cost ratio is a property of the clinical problem, not of the classifier,
# so ONE value of r is used for both models. Costs are hard to fix in
# practice: we show the whole trade-off and take the smallest r for which the
# recommended model (B) reaches a cross-validated recall of 95%. This is a
# threshold chosen under a recall constraint, read in ECM terms as "a missed
# cancer costs r times a false alarm". ECM per tumour in units of c(M|B).
ratios <- c(1, 2, 3, 5, 10, 20)
ecm_tab <- do.call(rbind, lapply(list(A = oA, B = oB), function(o) do.call(rbind, lapply(ratios, function(r) {
  m <- t(sapply(split(o, o$rep), function(d) {
    pf <- perf(d$y, d$prob, thr = 1 / (1 + r))
    c(pf[c("Recall", "Specificity", "Precision", "Accuracy")], ECM = (r * pf[["FN"]] + pf[["FP"]]) / nrow(d))
  }))
  data.frame(set = o$set[1], method = o$method[1], cost_ratio = r, threshold = 1 / (1 + r), t(colMeans(m)))
}))))
ecm_tab$model <- rep(c("A", "B"), each = length(ratios))
print(ecm_tab, row.names = FALSE, digits = 3)
save_tab(ecm_tab, "tab_cost_ratio_tradeoff")

target_recall <- 0.95
pick_r <- function(m) { d <- ecm_tab[ecm_tab$model == m, ]; ok <- d$cost_ratio[d$Recall >= target_recall]
  if (length(ok)) min(ok) else max(ratios) }
r_common <- pick_r("B")
r_star <- c(A = r_common, B = r_common)
cat("Cost ratio c(B|M)/c(M|B) used for both models:", r_common, "\n")

d_tr <- rbind(data.frame(ecm_tab[, c("model", "cost_ratio")], value = ecm_tab$Recall, measure = "Recall"),
              data.frame(ecm_tab[, c("model", "cost_ratio")], value = ecm_tab$Specificity, measure = "Specificity"),
              data.frame(ecm_tab[, c("model", "cost_ratio")], value = ecm_tab$Precision, measure = "Precision"))
p_tr <- ggplot(d_tr, aes(cost_ratio, value, colour = measure)) + geom_line() + geom_point() +
  geom_hline(yintercept = target_recall, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = r_common, linetype = "dotted", colour = "grey30") +
  facet_wrap(~ model, labeller = as_labeller(c(A = paste("Model A:", final$set[1], "+", final$method[1]),
                                               B = paste("Model B:", final$set[2], "+", final$method[2])))) +
  scale_x_log10(breaks = ratios) +
  labs(title = "Effect of the cost ratio on the Bayes (minimum ECM) rule, cross-validation",
       subtitle = "Cost ratio = cost of missing a malignant tumour / cost of a false alarm; dashed: recall target 0.95; dotted: r used",
       x = "Cost ratio c(B|M) / c(M|B) (log scale)", y = NULL, colour = NULL) + theme_proj
save_fig(p_tr, "fig_cost_ratio_tradeoff", w = 9.5, h = 4.8)

# ---- 4. The test set, used once ----------------------------------------------------------
fit_final <- function(s, m) {
  pp <- pipelines[[s]]$fit(Xtr)
  cl <- classifiers[[m]]$fit(pp$apply(Xtr), ytr)
  list(set = s, method = m, prep = pp, classifier = cl, predict = function(N) cl(pp$apply(N)))
}
finals <- list(A = fit_final(chA$choice$set, chA$choice$method),
               B = fit_final(chB$choice$set, chB$choice$method))
prob_te <- lapply(finals, function(f) f$predict(Xte))

ci_binom <- function(x, n) if (n > 0) binom.test(x, n)$conf.int else c(NA, NA)
fmt_ci <- function(est, ci) sprintf("%.3f [%.3f, %.3f]", est, ci[1], ci[2])
test_res <- do.call(rbind, lapply(c("A", "B"), function(m) do.call(rbind, lapply(unique(c(1, r_star[[m]], 10)), function(r) {
  p <- prob_te[[m]]; pf <- perf(yte, p, thr = 1 / (1 + r))
  rc <- roc(yte, p, levels = c("B", "M"), direction = "<", quiet = TRUE)
  ca <- as.numeric(ci.auc(rc, method = "delong"))
  data.frame(model = m, set = finals[[m]]$set, method = finals[[m]]$method,
             cost_ratio = r, threshold = 1 / (1 + r),
             TP = pf[["TP"]], FN = pf[["FN"]], FP = pf[["FP"]], TN = pf[["TN"]],
             AUC = fmt_ci(ca[2], ca[c(1, 3)]),
             Recall = fmt_ci(pf[["Recall"]], ci_binom(pf[["TP"]], pf[["TP"]] + pf[["FN"]])),
             Specificity = fmt_ci(pf[["Specificity"]], ci_binom(pf[["TN"]], pf[["TN"]] + pf[["FP"]])),
             Precision = fmt_ci(pf[["Precision"]], ci_binom(pf[["TP"]], pf[["TP"]] + pf[["FP"]])),
             F1 = round(pf[["F1"]], 3),
             Accuracy = fmt_ci(pf[["Accuracy"]], ci_binom(pf[["TP"]] + pf[["TN"]], length(yte))))
}))))
test_res <- unique(test_res)
print(test_res, row.names = FALSE)
save_tab(test_res, "tab_test_results")

# Operating points for the report: r = 1, the r used, and r = 10, for both
# models, CV next to test. The researcher can pick the cost ratio.
op <- do.call(rbind, lapply(c("A", "B"), function(m) do.call(rbind, lapply(unique(c(1, r_common, 10)), function(r) {
  e  <- ecm_tab[ecm_tab$model == m & ecm_tab$cost_ratio == r, ]
  pf <- perf(yte, prob_te[[m]], thr = 1 / (1 + r))
  data.frame(model = m, cost_ratio = r, threshold = round(1 / (1 + r), 3),
             CV_Recall = e$Recall, CV_Specificity = e$Specificity,
             Test_Recall = pf[["Recall"]], Test_Specificity = pf[["Specificity"]],
             Test_missed = pf[["FN"]], Test_false_alarms = pf[["FP"]])
}))))
print(op, row.names = FALSE, digits = 3)
save_tab(op, "tab_operating_points")

# CV next to test (threshold of the chosen cost ratio) for the report
cv_vs_test <- do.call(rbind, lapply(c("A", "B"), function(m) {
  e <- ecm_tab[ecm_tab$model == m & ecm_tab$cost_ratio == r_star[[m]], ]
  pf <- perf(yte, prob_te[[m]], thr = 1 / (1 + r_star[[m]]))
  data.frame(model = m, cost_ratio = r_star[[m]],
             CV_AUC = final$AUC[final$model == ifelse(m == "A", "A (all variables)", "B (after reduction)")],
             Test_AUC = pf[["AUC"]], CV_Recall = e$Recall, Test_Recall = pf[["Recall"]],
             CV_Specificity = e$Specificity, Test_Specificity = pf[["Specificity"]])
}))
print(cv_vs_test, row.names = FALSE, digits = 3)
save_tab(cv_vs_test, "tab_cv_vs_test")

# ROC and precision-recall curves on the test set
curves <- do.call(rbind, lapply(c("A", "B"), function(m) {
  p <- prob_te[[m]]; th <- sort(unique(c(0, p, 1)), decreasing = TRUE)
  do.call(rbind, lapply(th, function(t) {
    pr <- ifelse(p >= t, "M", "B")
    TP <- sum(pr == "M" & yte == "M"); FP <- sum(pr == "M" & yte == "B")
    data.frame(model = sprintf("%s: %s + %s", m, finals[[m]]$set, finals[[m]]$method),
               FPR = FP / sum(yte == "B"), TPR = TP / sum(yte == "M"),
               Precision = if (TP + FP > 0) TP / (TP + FP) else NA)
  }))
}))
p_roc <- ggplot(curves, aes(FPR, TPR, colour = model)) + geom_step(direction = "vh") +
  geom_abline(linetype = "dashed", colour = "grey60") + coord_equal() +
  labs(title = "ROC curves on the test set (170 tumours)", x = "False positive rate (1 - specificity)",
       y = "Recall (sensitivity)", colour = NULL) + theme_proj + theme(legend.direction = "vertical")
save_fig(p_roc, "fig_test_roc", w = 6, h = 6.4)
p_pr <- ggplot(curves[!is.na(curves$Precision), ], aes(TPR, Precision, colour = model)) + geom_path() +
  geom_hline(yintercept = mean(yte == "M"), linetype = "dashed", colour = "grey60") +
  coord_cartesian(ylim = c(0.3, 1)) +
  labs(title = "Precision-recall curves on the test set",
       subtitle = "Dashed line: precision of a classifier that ignores x (proportion of malignant tumours)",
       x = "Recall", y = "Precision", colour = NULL) + theme_proj + theme(legend.direction = "vertical")
save_fig(p_pr, "fig_test_precision_recall", w = 6, h = 5.6)

saveRDS(list(finals = finals, prob_test = prob_te, cost_ratio = r_star, chosen = final),
        "models/final_models.rds")
