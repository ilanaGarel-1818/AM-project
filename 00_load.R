
# ============================================================
# 00_load.R
# Purpose: Import and clean the Breast Cancer Wisconsin dataset
# Author: Ilana
# ============================================================

# 1. Set the random seed for reproducibility
set.seed(2026)


# 2. Import the original dataset
# The file has no column names, so header = FALSE.
# Each row represents one tumour observation.

wdbc <- read.csv("wdbc.data", header = FALSE)


# 3. Assign the 32 column names
# The order follows the original wdbc.names documentation.

colnames(wdbc) <- c(
  "id",
  "diagnosis",
  "radius_mean",
  "texture_mean",
  "perimeter_mean",
  "area_mean",
  "smoothness_mean",
  "compactness_mean",
  "concavity_mean",
  "concave_points_mean",
  "symmetry_mean",
  "fractal_dimension_mean",
  "radius_se",
  "texture_se",
  "perimeter_se",
  "area_se",
  "smoothness_se",
  "compactness_se",
  "concavity_se",
  "concave_points_se",
  "symmetry_se",
  "fractal_dimension_se",
  "radius_worst",
  "texture_worst",
  "perimeter_worst",
  "area_worst",
  "smoothness_worst",
  "compactness_worst",
  "concavity_worst",
  "concave_points_worst",
  "symmetry_worst",
  "fractal_dimension_worst"
)


# 4. Convert diagnosis into a factor
# B = Benign
# M = Malignant
# This establishes the intended category order for now.

wdbc$diagnosis <- factor(
  wdbc$diagnosis,
  levels = c("B", "M")
)


# 5. Remove the ID column
# ID only identifies each observation.
# It is not a numerical feature to use in the analysis.

wdbc$id <- NULL


# 6. Save the cleaned dataset
# saveRDS preserves the R data structure, including factor levels.

saveRDS(wdbc, "wdbc_clean.rds")


# 7. Print a confirmation message

cat("Dataset successfully imported and cleaned!\n")
