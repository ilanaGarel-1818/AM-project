# =============================================================================
# 22_variable_selection.R
# Dimension reduction (3/3): keeping ORIGINAL variables instead of components.
# A principal component needs all 30 measurements to be computed and is hard
# to explain to a pathologist; a small set of measured features is not.
# "Principal variables": choose variables one at a time so that the selected
# set explains (by linear regression) the largest possible share of the total
# variance of all 30 standardised variables; stop at 80%, the same threshold
# used for the number of PCs. PCA gives the upper bound for any k. The idea
# is inspired by the validation of a subset of variables against the PCs
# (Cadima and Jolliffe, Ch. 3); here it is used as a selection rule. The
# selection ignores the diagnosis, so a chosen variable may separate the
# classes poorly on its own: its univariate AUC is reported next to it.
# =============================================================================
source("R/00_setup.R")
source("R/30_pipelines.R")                       # pv_select(), cv_folds
yj  <- readRDS("models/yj_train.rds")
Ztr <- yj$apply(Xtr)

sel <- pv_select(Ztr, threshold = 0.80)
lam <- eigen(cor(Ztr), symmetric = TRUE)$values
path <- sel$path
path$pca_same_k <- cumsum(lam)[path$step] / 30
path$block <- block_of(path$variable)
uni <- read.csv("tables/tab_univariate_separation.csv")
path$univariate_AUC <- uni$AUC_dir[match(path$variable, uni$variable)]
print(path, row.names = FALSE)
save_tab(path, "tab_principal_variables")

d <- rbind(data.frame(k = path$step, explained = path$explained, method = "Principal variables (original variables)"),
           data.frame(k = path$step, explained = path$pca_same_k, method = "Principal components (upper bound)"))
p_pv <- ggplot(d, aes(k, 100 * explained, colour = method)) + geom_line() + geom_point(size = 2) +
  geom_hline(yintercept = 80, linetype = "dashed", colour = "grey40") +
  geom_text_repel(data = d[grepl("variables", d$method), ],
                  aes(label = path$variable), size = 2.8, colour = "grey20", direction = "y", nudge_y = -4) +
  scale_colour_manual(values = c("#E67E22", "#34495E"), name = NULL) +
  scale_x_continuous(breaks = path$step) +
  labs(title = "Share of the total variance kept by k original variables vs k components",
       subtitle = "Forward selection on the transformed training data; dashed line: 80%",
       x = "k", y = "% of total variance explained") + theme_proj
save_fig(p_pv, "fig_principal_variables", w = 8, h = 5)

# Stability: the same selection repeated inside each of the 50 CV training
# parts. Variables chosen in most folds are a stable choice.
freq <- table(unlist(lapply(cv_folds, function(f) {
  tr <- setdiff(seq_len(nrow(Xtr)), f$test)
  pv_select(yj_fit(Xtr[tr, ])$apply(Xtr[tr, ]), 0.80)$vars
})))
stab <- data.frame(variable = names(freq), folds_selected = as.integer(freq),
                   pct_folds = 100 * as.integer(freq) / length(cv_folds))
stab <- stab[order(-stab$folds_selected), ]
print(stab, row.names = FALSE)
save_tab(stab, "tab_principal_variables_stability")
