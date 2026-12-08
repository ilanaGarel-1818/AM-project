# =============================================================================
# 00_setup.R
# Sourced at the top of every script: packages, data, official train/test
# split, variable groups and small helper functions shared by the project.
# =============================================================================

# (warnings such as "package was built under R version x.y.z" only mean the
# package binary is slightly newer than the installed R; they are hidden here)
suppressWarnings(suppressPackageStartupMessages({
  library(ggplot2)      # figures
  library(ggrepel)      # non-overlapping labels in figures
  library(MASS)         # lda(), qda()
  library(class)        # knn(), knn.cv()
  library(pROC)         # ROC curves and AUC
  library(robustbase)   # covMcd(): Minimum Covariance Determinant
  library(rrcov)        # PcaHubert() (ROBPCA), Linda() / QdaCov() (robust LDA / QDA)
  library(cellWise)     # transfo(): robust Yeo-Johnson transformation
  library(classmap)     # class maps, silhouettes, stacked mosaic plots
}))

set.seed(2026)
dir.create("figures", showWarnings = FALSE)
dir.create("tables",  showWarnings = FALSE)
dir.create("models",  showWarnings = FALSE)

# ---- Data ----------------------------------------------------------------------
# UCI Breast Cancer Wisconsin (Diagnostic): 569 fine-needle aspirates (FNA) of
# breast masses. For every image, 10 characteristics of the cell nuclei were
# computed and summarised over the nuclei of the image by their mean, their
# standard error (se) and the mean of the three largest values (worst).
feat <- c("radius", "texture", "perimeter", "area", "smoothness",
          "compactness", "concavity", "concave_points", "symmetry",
          "fractal_dimension")
wdbc <- read.csv("data/wdbc.data", header = FALSE)
colnames(wdbc) <- c("id", "diagnosis", paste0(feat, "_mean"),
                    paste0(feat, "_se"), paste0(feat, "_worst"))
# Malignant is the first level: it is the "positive" class everywhere
# (recall = sensitivity = proportion of malignant tumours detected).
wdbc$diagnosis <- factor(wdbc$diagnosis, levels = c("M", "B"))
patient_id <- wdbc$id                   # kept apart: an identifier, not a predictor
wdbc$id <- NULL

# ---- Official split (created once by R/01_make_split.R) -------------------------
sp    <- readRDS("data/split.rds")
train <- wdbc[sp$idx, ]                 # 399 tumours (149 M, 250 B)
test  <- wdbc[-sp$idx, ]                # 170 tumours ( 63 M, 107 B)
Xtr   <- train[, -1]
Xte   <- test[, -1]
ytr   <- train$diagnosis
yte   <- test$diagnosis
id_tr <- patient_id[sp$idx]
id_te <- patient_id[-sp$idx]

# ---- Variable groups --------------------------------------------------------------
vars_mean  <- paste0(feat, "_mean")
vars_se    <- paste0(feat, "_se")
vars_worst <- paste0(feat, "_worst")
block_of   <- function(v) sub(".*_", "", v)                       # "mean", "se", "worst"
feat_of    <- function(v) sub("_(mean|se|worst)$", "", v)
# Perimeter and area are geometric functions of the radius of the same contour
# (perimeter ~ 2*pi*r, area ~ pi*r^2), so they carry almost no information that
# radius does not already carry. "core" = the 8 features without them.
feat_core  <- setdiff(feat, c("perimeter", "area"))
vars_core  <- c(paste0(feat_core, "_mean"), paste0(feat_core, "_se"), paste0(feat_core, "_worst"))

# ---- Look and feel ------------------------------------------------------------------
col_diag   <- c(M = "#C0392B", B = "#2471A3")
lab_diag   <- c(M = "Malignant", B = "Benign")
col_block  <- c(mean = "#1B9E77", se = "#D95F02", worst = "#7570B3")
theme_proj <- theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(colour = "grey30", size = 10),
        legend.position = "bottom", panel.grid.minor = element_blank())

save_fig <- function(p, name, w = 8, h = 5) {
  ggsave(file.path("figures", paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  invisible(p)
}
save_tab <- function(d, name, digits = 4) {
  num <- vapply(d, is.numeric, logical(1))
  d[num] <- lapply(d[num], round, digits)
  write.csv(d, file.path("tables", paste0(name, ".csv")), row.names = FALSE)
  invisible(d)
}

# ---- Small statistical helpers -------------------------------------------------------
# AUC of a single score for the malignant class (direction chosen from the data)
auc_of <- function(score, y = ytr) {
  as.numeric(auc(roc(y, score, levels = c("B", "M"), quiet = TRUE)))
}
# Squared Mahalanobis distances of the rows of X to (center, cov)
mahal2 <- function(X, center, cov) mahalanobis(as.matrix(X), center, cov)
# Stratified random split: the same proportion p of each class goes to training
strat_split <- function(y, p = 0.7) {
  sort(unlist(lapply(split(seq_along(y), y), function(i) i[sample.int(length(i), ceiling(p * length(i)))])))
}
# Moment coefficient of skewness
skewness <- function(x) { m <- mean(x); mean((x - m)^3) / mean((x - m)^2)^1.5 }
