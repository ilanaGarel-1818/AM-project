# =============================================================================
# 30_pipelines.R
# Shared machinery for every classification script (sourced, not run alone):
#   1. preprocessing steps (transformation, PCA, robust PCA, variable selection)
#   2. the "datasets" compared in the project, written as pipelines
#   3. the classifiers (LDA, QDA, Naive Bayes, k-NN, logistic, robust LDA/QDA)
#   4. the cross-validation engine and the performance measures
#
# Key principle: every quantity estimated from the data (transformation
# parameters, means, standard deviations, principal components, selected
# variables, classifier parameters) is estimated on the training part only and
# then applied to the part being predicted. Inside cross-validation this means
# the whole pipeline is re-estimated in every fold, so the CV estimate also
# accounts for the uncertainty of the preprocessing and of the reduction.
# =============================================================================

# -----------------------------------------------------------------------------
# 1. Preprocessing steps. Each *_fit() learns from a training matrix and
#    returns a function that applies exactly the same operation to new rows.
# -----------------------------------------------------------------------------

# Robust Yeo-Johnson transformation (Raymaekers and Rousseeuw, 2024; cellWise).
# Each variable is first standardised robustly (median, MAD-type scale), then
# transformed with the Yeo-Johnson family, whose parameter lambda is estimated
# so that the central part of the data is as close to normal as possible.
# After the robust standardisation about half of the values are negative, so
# Box-Cox (J&W Sec. 4.8, positive values only) cannot be used; Yeo-Johnson
# extends it to the whole real line.
yj_fit <- function(X) {
  tf <- suppressMessages(suppressWarnings(
    transfo(as.matrix(X), type = "YJ", robust = TRUE, standardize = TRUE,
            checkPars = list(silent = TRUE))))
  nm <- colnames(X)
  list(apply = function(N) {
         Z <- transfo_newdata(as.matrix(N[, nm, drop = FALSE]), tf)
         colnames(Z) <- nm
         Z
       },
       lambda = setNames(tf$lambdahats, nm))
}

# Classical PCA on the correlation matrix (variables standardised with the
# training means and standard deviations). Each component is oriented so that
# the sum of its loadings is positive (PC1: higher score = larger, more
# irregular nuclei).
pca_fit <- function(Z, k) {
  mu <- colMeans(Z); s <- apply(Z, 2, sd)
  e  <- eigen(cor(Z), symmetric = TRUE)
  V  <- e$vectors[, 1:k, drop = FALSE]
  V  <- sweep(V, 2, sign(colSums(V)), `*`)
  dimnames(V) <- list(colnames(Z), paste0("PC", 1:k))
  list(apply = function(N) scale(N, mu, s) %*% V,
       loadings = V, eigenvalues = e$values)
}

# Robust PCA: ROBPCA (Hubert, Rousseeuw and Vanden Branden, 2005), rrcov::PcaHubert.
# Input is already robustly standardised by yj_fit(), so no extra scaling.
robpca_fit <- function(Z, k) {
  r <- PcaHubert(Z, k = k, kmax = k, alpha = 0.75, scale = FALSE)
  V <- getLoadings(r)[, 1:k, drop = FALSE]
  V <- sweep(V, 2, sign(colSums(V)), `*`)
  colnames(V) <- paste0("RPC", 1:k)
  ctr <- getCenter(r)
  list(apply = function(N) sweep(as.matrix(N), 2, ctr) %*% V,
       loadings = V, eigenvalues = getEigenvalues(r))
}

# Principal variables: a subset of the ORIGINAL variables that reproduces as
# much of the total (standardised) variance as possible. For a subset S the
# proportion of variance of all p variables explained by their linear
# regression on S is  tr(R_.S R_SS^-1 R_S.) / p  (the same quantity that PCA
# maximises, but restricted to original variables, which are easier to
# measure and to explain). Variables are added one at a time (forward search)
# until the same 80% threshold used for the number of PCs is reached.
pv_select <- function(Z, threshold = 0.80, kmax = 15) {
  R <- cor(Z); p <- ncol(R)
  expl <- function(S) {
    RS <- R[, S, drop = FALSE]
    sum(diag(RS %*% solve(R[S, S, drop = FALSE], t(RS)))) / p
  }
  S <- character(0); path <- NULL
  repeat {
    cand <- setdiff(colnames(R), S)
    v <- vapply(cand, function(s) expl(c(S, s)), numeric(1))
    S <- c(S, names(which.max(v)))
    path <- rbind(path, data.frame(step = length(S), variable = tail(S, 1),
                                   explained = max(v)))
    if (max(v) >= threshold || length(S) >= kmax) break
  }
  list(vars = S, path = path)
}

# -----------------------------------------------------------------------------
# 2. The datasets compared in the project, written as pipelines.
#    fit(X) receives the raw training variables and returns apply(N), which
#    turns raw rows into the classifier inputs. force() fixes the argument
#    when the pipeline is created (otherwise a loop would give every pipeline
#    the last value of its loop variable).
# -----------------------------------------------------------------------------
pipe_identity <- function(vars) { force(vars); function(X) {
  list(apply = function(N) as.matrix(N[, vars, drop = FALSE]))
}}
pipe_yj <- function(vars) { force(vars); function(X) {
  t1 <- yj_fit(X[, vars, drop = FALSE])
  list(apply = function(N) t1$apply(N))
}}
pipe_pca <- function(k) { force(k); function(X) {
  t1 <- yj_fit(X); p1 <- pca_fit(t1$apply(X), k)
  list(apply = function(N) p1$apply(t1$apply(N)))
}}
pipe_robpca <- function(k) { force(k); function(X) {
  t1 <- yj_fit(X); p1 <- robpca_fit(t1$apply(X), k)
  list(apply = function(N) p1$apply(t1$apply(N)))
}}
pipe_pv <- function(threshold = 0.80) { force(threshold); function(X) {
  t1 <- yj_fit(X); Z <- t1$apply(X); s <- pv_select(Z, threshold)$vars
  list(apply = function(N) t1$apply(N)[, s, drop = FALSE], vars = s)
}}

all_vars <- c(vars_mean, vars_se, vars_worst)
# Numbers of components to compare: the values suggested by the course criteria
# on the training set (computed in R/20_pca.R: scree-plot elbow, 80% of the
# variance, eigenvalue above the mean, 90% of the variance). These criteria only
# define the candidates; the final number is chosen by cross-validated
# classification (R/40), a supervised criterion.
pca_k <- if (file.exists("tables/tab_pca_criteria.csv")) {
  cr <- read.csv("tables/tab_pca_criteria.csv")
  tapply(cr$criterion, cr$k, paste, collapse = " = ")
} else c("3" = "Elbow of the scree plot", "4" = "80% of total variance",
         "6" = "Eigenvalue above the mean (= 1) = 90% of total variance")
pipelines <- list(
  full       = list(fit = pipe_identity(all_vars), p = 30, stage = "all variables",
                    what = "All 30 variables, original scale"),
  full_yj    = list(fit = pipe_yj(all_vars), p = 30, stage = "all variables",
                    what = "All 30 variables, robust Yeo-Johnson transformed"),
  core_yj    = list(fit = pipe_yj(vars_core), p = 24, stage = "reduced",
                    what = "24 variables: perimeter and area removed (functions of radius)"),
  mean_yj    = list(fit = pipe_yj(vars_mean), p = 10, stage = "reduced",
                    what = "Mean block only (typical nucleus)"),
  se_yj      = list(fit = pipe_yj(vars_se), p = 10, stage = "reduced",
                    what = "Standard-error block only (variability between nuclei)"),
  worst_yj   = list(fit = pipe_yj(vars_worst), p = 10, stage = "reduced",
                    what = "Worst block only (most extreme nuclei)"),
  pv80       = list(fit = pipe_pv(0.80), p = NA, stage = "reduced",
                    what = "Principal variables: original variables explaining 80% of the variance")
)
for (k in names(pca_k)) {
  pipelines[[paste0("pca", k)]] <- list(fit = pipe_pca(as.integer(k)), p = as.integer(k), stage = "reduced",
                                        what = sprintf("First %s PCs (%s)", k, pca_k[[k]]))
  pipelines[[paste0("robpca", k)]] <- list(fit = pipe_robpca(as.integer(k)), p = as.integer(k), stage = "reduced",
                                           what = sprintf("First %s robust PCs, ROBPCA (%s)", k, pca_k[[k]]))
}

# -----------------------------------------------------------------------------
# 3. Classifiers. Each one is fitted on a training matrix Z with labels y and
#    returns a function giving P(malignant | x) for new rows. The Bayes rule
#    with estimated priors and equal costs assigns to M when P(M | x) > 0.5;
#    other costs change only this threshold (see R/40_final_model.R).
# -----------------------------------------------------------------------------
priors_of <- function(y) c(M = mean(y == "M"), B = mean(y == "B"))

# Posterior probability of M for two normal classes (Johnson and Wichern,
# Sec. 11.3): log p_k f_k(x) = log p_k - 0.5 log|S_k| - 0.5 (x - m_k)' S_k^-1 (x - m_k).
# Working on the log scale avoids numerical underflow far from the classes.
gauss_post <- function(N, mu, S, prior) {
  lk <- sapply(c("M", "B"), function(k)
    log(prior[[k]]) - 0.5 * as.numeric(determinant(S[[k]])$modulus) -
      0.5 * mahalanobis(N, mu[[k]], S[[k]]))
  if (is.null(dim(lk))) lk <- matrix(lk, nrow = 1)
  plogis(lk[, 1] - lk[, 2])
}

fit_lda <- function(Z, y) {
  mu <- lapply(c(M = "M", B = "B"), function(k) colMeans(Z[y == k, , drop = FALSE]))
  n  <- table(y)[c("M", "B")]
  Sp <- ((n[["M"]] - 1) * cov(Z[y == "M", , drop = FALSE]) +
         (n[["B"]] - 1) * cov(Z[y == "B", , drop = FALSE])) / (sum(n) - 2)   # pooled covariance
  pr <- priors_of(y)
  function(N) gauss_post(as.matrix(N), mu, list(M = Sp, B = Sp), pr)
}
fit_qda <- function(Z, y) {
  mu <- lapply(c(M = "M", B = "B"), function(k) colMeans(Z[y == k, , drop = FALSE]))
  S  <- lapply(c(M = "M", B = "B"), function(k) cov(Z[y == k, , drop = FALSE]))
  pr <- priors_of(y)
  function(N) gauss_post(as.matrix(N), mu, S, pr)
}
# Robust LDA / QDA: the same rules with the class means and covariances replaced
# by Minimum Covariance Determinant (MCD) estimates (rrcov::Linda, rrcov::QdaCov),
# so that a few atypical tumours cannot pull the estimates. Note: with 30
# variables a training fold has about 119 malignant tumours and the MCD keeps
# only part of them, so the robust 30 x 30 estimates can be unstable.
fit_rlda <- function(Z, y) {
  m  <- Linda(Z, y, method = "mcd")
  mu <- list(M = m@center["M", ], B = m@center["B", ])
  pr <- priors_of(y)
  function(N) gauss_post(as.matrix(N), mu, list(M = m@cov, B = m@cov), pr)
}
fit_rqda <- function(Z, y) {
  m  <- QdaCov(Z, y)
  mu <- list(M = m@center["M", ], B = m@center["B", ])
  S  <- list(M = m@cov[, , which(levels(y) == "M")], B = m@cov[, , which(levels(y) == "B")])
  pr <- priors_of(y)
  function(N) gauss_post(as.matrix(N), mu, S, pr)
}
# Naive Bayes: variables treated as independent within each class, so the
# class density is the product of univariate densities.
#   gaussian: each univariate density is normal (mean, sd of the class)
#   kernel:   each univariate density is a Gaussian kernel density estimate
#             (bandwidth by Silverman's rule of thumb, bw.nrd0)
fit_nb <- function(Z, y, kernel = FALSE) {
  pr <- priors_of(y)
  dens <- lapply(c(M = "M", B = "B"), function(k) {
    Zk <- Z[y == k, , drop = FALSE]
    lapply(seq_len(ncol(Zk)), function(j) {
      x <- Zk[, j]
      if (kernel) { h <- bw.nrd0(x); function(t) sapply(t, function(u) mean(dnorm((u - x) / h)) / h) }
      else        { m <- mean(x); s <- sd(x); function(t) dnorm(t, m, s) }
    })
  })
  function(N) {
    N <- as.matrix(N)
    lk <- sapply(c("M", "B"), function(k)
      log(pr[[k]]) + rowSums(sapply(seq_len(ncol(N)), function(j)
        log(pmax(dens[[k]][[j]](N[, j]), 1e-300)))))
    if (is.null(dim(lk))) lk <- matrix(lk, nrow = 1)
    plogis(lk[, 1] - lk[, 2])
  }
}
fit_nb_gauss  <- function(Z, y) fit_nb(Z, y, kernel = FALSE)
fit_nb_kernel <- function(Z, y) fit_nb(Z, y, kernel = TRUE)

# k-nearest neighbours. Distances depend on the units, so variables are
# standardised with the training means and sds. The number of neighbours k is
# chosen inside the training data by leave-one-out (class::knn.cv), among the
# odd values 1, 3, ..., 31 (odd: no ties between two classes); the smallest
# leave-one-out error wins and ties go to the larger k (smoother boundary).
# P(M | x) is the proportion of malignant tumours among the k neighbours.
knn_grid <- seq(1, 31, 2)
fit_knn <- function(Z, y) {
  mu <- colMeans(Z); s <- apply(Z, 2, sd); Zs <- scale(Z, mu, s)
  err <- vapply(knn_grid, function(k) mean(knn.cv(Zs, y, k = k) != y), numeric(1))
  k <- max(knn_grid[err == min(err)])
  f <- function(N) {
    Ns <- scale(as.matrix(N), mu, s)
    nn <- knn(Zs, Ns, y, k = k, prob = TRUE)
    pw <- attr(nn, "prob")                       # proportion of the winning class
    ifelse(nn == "M", pw, 1 - pw)
  }
  attr(f, "k") <- k
  f
}
# Logistic regression (Johnson and Wichern, Sec. 11.7), unpenalised maximum
# likelihood on standardised inputs. With (quasi-)complete separation the
# maximum-likelihood estimate does not exist (coefficients diverge).
# Warnings such as "fitted probabilities numerically 0 or 1" (separation) are
# kept as an attribute instead of being printed in every fold.
fit_logistic <- function(Z, y) {
  mu <- colMeans(Z); s <- apply(Z, 2, sd)
  d  <- data.frame(yM = as.numeric(y == "M"), scale(Z, mu, s))
  w  <- character(0)
  m  <- withCallingHandlers(glm(yM ~ ., family = binomial, data = d),
          warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  f <- function(N) {
    Nd <- as.data.frame(scale(as.matrix(N), mu, s))
    as.numeric(predict(m, newdata = Nd, type = "response"))
  }
  attr(f, "warnings") <- unique(w)
  f
}

classifiers <- list(
  lda       = list(fit = fit_lda,       family = "normal-based", label = "LDA"),
  qda       = list(fit = fit_qda,       family = "normal-based", label = "QDA"),
  rlda      = list(fit = fit_rlda,      family = "robust",       label = "Robust LDA (MCD)"),
  rqda      = list(fit = fit_rqda,      family = "robust",       label = "Robust QDA (MCD)"),
  nb_gauss  = list(fit = fit_nb_gauss,  family = "naive Bayes",  label = "Naive Bayes (normal)"),
  nb_kernel = list(fit = fit_nb_kernel, family = "naive Bayes",  label = "Naive Bayes (kernel)"),
  knn       = list(fit = fit_knn,       family = "distance",     label = "k-NN"),
  logistic  = list(fit = fit_logistic,  family = "regression",   label = "Logistic regression")
)
# Order used to break ties in favour of the simpler, more interpretable model
simplicity <- c("lda", "logistic", "nb_gauss", "qda", "knn", "nb_kernel", "rlda", "rqda")

# -----------------------------------------------------------------------------
# 4. Cross-validation and performance measures
# -----------------------------------------------------------------------------
# Stratified 5-fold cross-validation repeated 10 times (course notes: k = 5 is
# the usual choice and the splitting is repeated to smooth the effect of a
# particular partition). The folds are drawn once and saved, and every
# pipeline and classifier uses the SAME folds: differences between models are
# then not due to different partitions. The folds are shipped in
# data/cv_folds.rds; the caret package is needed only to recreate them.
make_folds <- function(y, k = 5, times = 10, seed = 2026) {
  out <- list()
  for (r in seq_len(times)) {
    set.seed(seed + r)
    f <- caret::createFolds(y, k = k, list = TRUE, returnTrain = FALSE)
    for (j in seq_along(f)) out[[length(out) + 1]] <- list(rep = r, fold = j, test = f[[j]])
  }
  out
}
if (!file.exists("data/cv_folds.rds")) saveRDS(make_folds(ytr), "data/cv_folds.rds")
cv_folds <- readRDS("data/cv_folds.rds")

# Performance measures from the confusion matrix (positive class = M)
#   recall (sensitivity) = TP / (TP + FN)   malignant tumours detected
#   specificity          = TN / (TN + FP)   benign tumours correctly cleared
#   precision            = TP / (TP + FP)   tumours called malignant that are
#   F1 = 2 * precision * recall / (precision + recall)
#   accuracy = (TP + TN) / n ;  AUC = area under the ROC curve (threshold-free)
perf <- function(y, p, thr = 0.5) {
  pred <- ifelse(p > thr, "M", "B")
  TP <- sum(pred == "M" & y == "M"); FN <- sum(pred == "B" & y == "M")
  FP <- sum(pred == "M" & y == "B"); TN <- sum(pred == "B" & y == "B")
  rec <- TP / (TP + FN); prec <- if (TP + FP > 0) TP / (TP + FP) else NA
  c(AUC = as.numeric(auc(roc(y, p, levels = c("B", "M"), direction = "<", quiet = TRUE))),
    Recall = rec, Specificity = TN / (TN + FP), Precision = prec,
    F1 = if (is.na(prec) || prec + rec == 0) NA else 2 * prec * rec / (prec + rec),
    Accuracy = (TP + TN) / length(y), TP = TP, FN = FN, FP = FP, TN = TN)
}

# Runs one pipeline with several classifiers over all CV folds.
# The preprocessing is fitted once per fold and shared by the classifiers.
# Returns the out-of-fold predictions (one per tumour and repetition).
cv_pipeline <- function(set_name, methods = names(classifiers),
                        X = Xtr, y = ytr, folds = cv_folds) {
  pipe <- pipelines[[set_name]]
  res <- lapply(folds, function(f) {
    tr <- setdiff(seq_len(nrow(X)), f$test)
    pp <- pipe$fit(X[tr, , drop = FALSE])
    Ztr <- pp$apply(X[tr, , drop = FALSE]); Zte <- pp$apply(X[f$test, , drop = FALSE])
    do.call(rbind, lapply(methods, function(m) {
      cl <- classifiers[[m]]$fit(Ztr, y[tr])
      data.frame(set = set_name, method = m, rep = f$rep, fold = f$fold,
                 row = f$test, y = y[f$test], prob = cl(Zte), p = ncol(Ztr),
                 k_nn = if (is.null(attr(cl, "k"))) NA else attr(cl, "k"),
                 warn = length(attr(cl, "warnings")) > 0)
    }))
  })
  do.call(rbind, res)
}

# Summary of out-of-fold predictions: the measures are computed for each
# repetition (every tumour predicted once) and then averaged; the standard
# deviation over the 10 repetitions shows how much they depend on the partition.
summarise_cv <- function(oof, thr = 0.5) {
  keys <- unique(oof[, c("set", "method")])
  do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    d <- oof[oof$set == keys$set[i] & oof$method == keys$method[i], ]
    m <- t(sapply(split(d, d$rep), function(r) perf(r$y, r$prob, thr)[1:6]))
    data.frame(set = keys$set[i], method = keys$method[i], p = round(mean(d$p), 1),
               t(colMeans(m)), setNames(as.list(apply(m, 2, sd)), paste0(colnames(m), "_sd")),
               folds_with_warnings = sum(tapply(d$warn, paste(d$rep, d$fold), any)),
               check.names = FALSE)
  }))
}
