# =============================================================================
# 41_class_maps.R
# Explaining the classification results (course Ch. 5, "Explaining
# classification results"; Raymaekers, Rousseeuw and Hubert, 2022; R package
# classmap). For each tumour:
#   PAC (probability of the alternative class): posterior probability of the
#       class it does NOT belong to; PAC > 0.5 means misclassified.
#   farness: how far the tumour is from its own class, as a probability
#       (> 0.99: atypical for its class; far from both classes: overall outlier).
# Class map = farness vs PAC; silhouette plot = distribution of 1 - 2 PAC;
# stacked mosaic plot = the confusion matrix with the overall outliers apart.
# Applied to the final model after dimension reduction (model B).
# =============================================================================
source("R/00_setup.R")
source("R/30_pipelines.R")
fm  <- readRDS("models/final_models.rds")
mB  <- fm$finals$B
Ztr <- mB$prep$apply(Xtr); Zte <- mB$prep$apply(Xte)
colnames(Ztr) <- colnames(Zte) <- paste0("X", seq_len(ncol(Ztr)))

# classmap re-fits the discriminant rule with its own code (classical means and
# covariances, class proportions as priors) on the same input variables, so it
# matches our classifier with equal costs (threshold 0.5).
if (mB$method %in% c("lda", "rlda", "qda", "rqda")) {
  rule <- ifelse(mB$method %in% c("lda", "rlda"), "LDA", "QDA")
  vtr <- vcr.da.train(Ztr, ytr, rule = rule)
  vte <- vcr.da.newdata(Zte, yte, vtr)
} else if (mB$method == "knn") {
  k <- attr(mB$classifier, "k")
  vtr <- vcr.knn.train(scale(Ztr), ytr, k = k)
  vte <- vcr.knn.newdata(scale(Zte, attr(scale(Ztr), "scaled:center"), attr(scale(Ztr), "scaled:scale")), yte, vtr, LOO = TRUE)
} else {
  message("Final classifier has no classmap method: LDA on the same inputs is used to explain it")
  vtr <- vcr.da.train(Ztr, ytr, rule = "LDA"); vte <- vcr.da.newdata(Zte, yte, vtr)
}
agree <- mean(vte$predint == ifelse(fm$prob_test$B > 0.5, 1, 2))
cat("Agreement between classmap's rule and model B (threshold 0.5) on the test set:", agree, "\n")

cols <- unname(col_diag[c("M", "B")]); labs2 <- unname(lab_diag[c("M", "B")])
png("figures/fig_classmap_test.png", width = 3200, height = 1600, res = 300)
par(mfrow = c(1, 2))
classmap(vte, "M", classCols = cols, classLabels = labs2, main = "Test set: malignant tumours", cex = 0.9)
classmap(vte, "B", classCols = cols, classLabels = labs2, main = "Test set: benign tumours", cex = 0.9)
dev.off()
png("figures/fig_classmap_train.png", width = 3200, height = 1600, res = 300)
par(mfrow = c(1, 2))
classmap(vtr, "M", classCols = cols, classLabels = labs2, main = "Training set: malignant tumours", cex = 0.9)
classmap(vtr, "B", classCols = cols, classLabels = labs2, main = "Training set: benign tumours", cex = 0.9)
dev.off()
# Silhouette plot and stacked mosaic plot drawn with our own ggplot2 code from
# the PAC and farness values computed by classmap (the package's own plotting
# functions use ggplot2 arguments that recent versions have deprecated).
#   silhouette width s(i) = 1 - 2 PAC(i): close to 1 = confidently correct,
#   negative = misclassified.
given <- factor(c("M", "B")[vte$yintnew], levels = c("M", "B"))
pred  <- factor(c("M", "B")[vte$predint], levels = c("M", "B"))
sil <- data.frame(given = given, predicted = pred, s = 1 - 2 * vte$PAC)
sil <- sil[order(sil$given, -sil$s), ]
sil$pos <- ave(seq_along(sil$s), sil$given, FUN = seq_along)
sil_mean <- aggregate(s ~ given, sil, mean)
sil_lab <- setNames(sprintf("%s (mean s = %.2f)", lab_diag[as.character(sil_mean$given)], sil_mean$s),
                    as.character(sil_mean$given))
p_sil <- ggplot(sil, aes(s, pos, fill = predicted)) + geom_col(width = 1, orientation = "y") +
  geom_vline(xintercept = 0, colour = "grey30") +
  facet_wrap(~ given, ncol = 1, scales = "free_y", labeller = as_labeller(sil_lab)) +
  scale_y_reverse() +
  scale_fill_manual(values = col_diag, labels = lab_diag, name = "Predicted class", drop = FALSE) +
  labs(title = "Silhouette plot, test set", subtitle = "s(i) = 1 - 2 PAC(i); negative values = misclassified tumours",
       x = "Silhouette width s(i)", y = NULL) +
  theme_proj + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(),
                     strip.text = element_text(face = "bold", hjust = 0))
save_fig(p_sil, "fig_silhouette_test", w = 7, h = 5)

# Stacked mosaic plot: column width = share of each given class; inside each
# column, the share predicted as M, as B, or flagged as an overall outlier
# (far from both classes: overall farness > 0.99).
pcat <- factor(ifelse(vte$ofarness > 0.99, "outlier", as.character(pred)), levels = c("M", "B", "outlier"))
tab  <- as.data.frame(table(given = given, predicted = pcat))
w    <- prop.table(table(given))
tab$xmin <- c(0, cumsum(w))[as.integer(tab$given)]
tab$xmax <- cumsum(w)[as.integer(tab$given)]
tab$frac <- tab$Freq / ave(tab$Freq, tab$given, FUN = sum)
tab <- tab[order(tab$given, tab$predicted), ]
tab$ymax <- ave(tab$frac, tab$given, FUN = cumsum); tab$ymin <- tab$ymax - tab$frac
p_mos <- ggplot(tab[tab$Freq > 0, ]) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = predicted),
            colour = "white", linewidth = 1) +
  geom_text(aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = Freq), colour = "white", size = 4) +
  scale_fill_manual(values = c(col_diag, outlier = "grey40"),
                    labels = c(lab_diag, outlier = "Overall outlier"), name = "Predicted class") +
  scale_x_continuous(breaks = (c(0, head(cumsum(w), -1)) + cumsum(w)) / 2, labels = lab_diag[names(w)]) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Stacked mosaic plot, test set", subtitle = "Column width = class size; numbers = tumours",
       x = "Given class", y = "Share of the given class") + theme_proj
save_fig(p_mos, "fig_stacked_mosaic_test", w = 6, h = 5)

# ---- Tables: the tumours that deserve a second look ------------------------------
explain <- function(v, y, id, prob, set) {
  data.frame(set = set, patient_id = id, diagnosis = y,
             predicted = c("M", "B")[v$predint], P_M = prob, PAC = v$PAC, farness = v$farness,
             status = ifelse(v$PAC > 0.5 & v$farness > 0.99, "misclassified and far from own class",
                      ifelse(v$PAC > 0.5, "misclassified",
                      ifelse(v$farness > 0.99, "correct but atypical for its class", "regular"))))
}
ex_te <- explain(vte, yte, id_te, fm$prob_test$B, "test")
ex_tr <- explain(vtr, ytr, id_tr, mB$classifier(mB$prep$apply(Xtr)), "training (in-sample)")
# flag_review from R/13: robust MCD outlier on the 8 core mean variables, or
# bad leverage point in the ROBPCA outlier map
of <- readRDS("models/outlier_flags_train.rds")
ex_tr$flag_review_R13 <- of$flag_review[match(seq_len(nrow(Xtr)), of$row)]
mis_tr <- ex_tr$PAC > 0.5
link <- data.frame(misclassified_training = sum(mis_tr),
                   of_which_in_review_list_R13 = sum(mis_tr & ex_tr$flag_review_R13),
                   review_list_size = sum(ex_tr$flag_review_R13))
print(link, row.names = FALSE)
save_tab(link, "tab_classmap_vs_outliers")
flag <- function(d) d[d$status != "regular", ][order(-d$PAC[d$status != "regular"]), ]
save_tab(flag(ex_te), "tab_classmap_test_flagged")
save_tab(flag(ex_tr), "tab_classmap_train_flagged")
summ <- rbind(data.frame(set = "test", as.data.frame(table(status = ex_te$status))),
              data.frame(set = "training", as.data.frame(table(status = ex_tr$status))))
print(summ, row.names = FALSE)
save_tab(summ, "tab_classmap_summary")
print(flag(ex_te), row.names = FALSE, digits = 3)
