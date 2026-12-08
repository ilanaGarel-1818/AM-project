# =============================================================================
# run_all.R
# Runs the whole project in order. Open AM-breast-cancer-wdbc.Rproj in RStudio
# (so that the working directory is the project folder) and run:
#     source("run_all.R")
# Total time: about 15 minutes on a laptop. All results are written to
# figures/ and tables/; intermediate objects to models/.
# =============================================================================
steps <- c(
  "R/10_data_description.R",        # preliminary analysis
  "R/11_correlation_structure.R",
  "R/12_normality_transformation.R",
  "R/13_outliers.R",
  "R/20_pca.R",                     # dimension reduction
  "R/21_cca.R",
  "R/22_variable_selection.R",
  "R/31_classification_full.R",     # classification, all variables
  "R/32_classification_reduced.R",  # classification, reduced datasets
  "R/40_final_model.R",             # model choice, costs, test set
  "R/41_class_maps.R",              # explaining the results
  "R/42_split_robustness.R"         # variability over other splits
)

# Install any missing package (only the first time)
pkgs <- c("ggplot2", "ggrepel", "MASS", "class", "pROC", "robustbase",
          "rrcov", "cellWise", "classmap")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)

# data/split.rds and data/cv_folds.rds are included in the project; only if
# they are deleted is the caret package needed to recreate them.
if (!file.exists("data/split.rds")) source("R/01_make_split.R")
timing <- data.frame(script = steps, minutes = NA)
for (i in seq_along(steps)) {
  cat("\n==========", steps[i], "==========\n")
  t0 <- Sys.time()
  source(steps[i], local = new.env(), echo = FALSE)
  timing$minutes[i] <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
}
print(timing, row.names = FALSE)
writeLines(capture.output(sessionInfo()), "tables/session_info.txt")
cat("\nDone. Figures in figures/, tables in tables/.\n")
