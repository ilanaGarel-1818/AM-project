# Breast Cancer Wisconsin (Diagnostic) — Multivariate Analysis project

Multivariate Analysis (Análise Multivariada), Instituto Superior Técnico, 2026/2027
Ilana Garellick · José Maria Zuzarte Reis · Mariana Serra · Miguel Azevedo · Maria Eduarda Cunha

Can the diagnosis of a breast mass (malignant or benign) be predicted from 30 measurements of the cell nuclei in a fine-needle aspirate image? And how many of those measurements are really needed?

## How to run

1. Install R (≥ 4.1) and RStudio.
2. Install the packages once:

   ```r
   install.packages(c("ggplot2", "ggrepel", "MASS", "class", "pROC", "robustbase",
                      "rrcov", "cellWise", "classmap"))
   ```

   (`run_all.R` also installs any missing package. If R says "Updating loaded packages", restart R first: Session > Restart R.)
3. Open `AM-breast-cancer-wdbc.Rproj`, so that the working directory is the project folder.
4. Run `source("run_all.R")`. This takes about 10–15 minutes. Every figure goes to `figures/`, every table to `tables/`, and intermediate objects to `models/`.

Each script can also be run on its own, in the order below. `R/00_setup.R` and `R/30_pipelines.R` are sourced by the others. The figures and tables of the last full run are already included, so the results can be read without running anything.

## Where each part of the assignment is answered

| Assignment point | Script | Main outputs |
|---|---|---|
| Data and split | `R/00_setup.R`, `R/01_make_split.R` | `data/split.rds`, `fig_class_balance` |
| 2. Preliminary analysis | `R/10_data_description.R` | `tab_data_checks`, `tab_univariate_separation`, `fig_univariate_auc`, `fig_boxplots_mean` |
| | `R/11_correlation_structure.R` | `fig_correlation_matrix`, `tab_spectral_redundancy`, `fig_correlation_difference_by_class` |
| | `R/12_normality_transformation.R` | `tab_shape_summary`, `fig_transformation_examples`, `fig_chisq_qq_by_class` |
| | `R/13_outliers.R` | `fig_distance_distance`, `fig_robpca_outlier_map`, `tab_outlier_flags_all`, `tab_outliers_top10` |
| 3. Classification (all variables) | `R/31_classification_full.R` | `tab_cv_full`, `tab_boxM`, `tab_error_aper_loo_cv`, `fig_fisher_scores`, `fig_knn_k` |
| 4. Dimension reduction | `R/20_pca.R` | `fig_pca_scree`, `tab_pca_criteria`, `fig_pca_correlations`, `fig_pca_biplot`, `fig_pca_variance_vs_auc` |
| | `R/21_cca.R` | `tab_cca_tests`, `tab_cca_structure_correlations`, `fig_cca_mean_se` |
| | `R/22_variable_selection.R` | `tab_principal_variables`, `fig_principal_variables` |
| 5. Classification (reduced data) | `R/32_classification_reduced.R` | `tab_cv_reduced`, `fig_cv_vs_number_of_pcs` |
| Model choice, costs, test set | `R/40_final_model.R` | `fig_cv_heatmap_auc`, `tab_chosen_models`, `fig_cost_ratio_tradeoff`, `tab_operating_points`, `tab_test_results`, `fig_test_roc` |
| 6. Explaining the results | `R/41_class_maps.R` | `fig_classmap_test`, `fig_silhouette_test`, `fig_stacked_mosaic_test`, `tab_classmap_*` (incl. `tab_classmap_vs_outliers`) |
| Robustness to the split | `R/42_split_robustness.R` | `fig_split_robustness`, `tab_split_robustness_summary` |

Methodological choices and their justification: `decisions/DECISIONS.md` (internal).

## Design

All exploration and every model choice use only the 399 training tumours. The 170 test tumours are used once, at the end. Each dataset (original, transformed, blocks, PCA, robust PCA, principal variables) is a pipeline re-estimated inside every fold of a stratified 5-fold cross-validation repeated 10 times with fixed folds, so there is no leakage and all models are compared on the same partitions. The decision threshold follows the minimum expected cost of misclassification rule, with one cost ratio for both models (r = 3, the smallest value giving 95% cross-validated recall for model B, then applied unchanged to model A). Operating points for r = 1, 3 and 10 are in `tables/tab_operating_points.csv`.

## Main results (official split)

| | Model A: all variables | Model B: after reduction |
|---|---|---|
| Inputs | 30 variables, Yeo-Johnson transformed | first 6 principal components |
| Classifier | LDA | LDA |
| CV AUC (5-fold × 10) | 0.990 | 0.993 |
| Cost ratio c(B\|M)/c(M\|B) | 3 | 3 |
| Test recall | 0.952 (60/63) | 0.984 (62/63) |
| Test specificity | 0.981 (105/107) | 0.953 (102/107) |
| Test AUC | 0.995 | 0.998 |

With 6 components nothing is lost relative to the 30 variables; at the same threshold the reduced model detects two more cancers and raises three more false alarms on the test set.

## Folder structure

```
R/            analysis scripts (numbered in running order)
data/         wdbc.data (UCI), split.rds (official split), cv_folds.rds (CV folds)
figures/      all figures (PNG, 300 dpi)
tables/       all tables (CSV)
models/       intermediate R objects created by the scripts
decisions/    DECISIONS.md: choices and justifications
report/       report and slides
run_all.R     runs the whole analysis
```

## Who did what

| | Main responsibility |
|---|---|
| Ilana Garellick | data description and univariate analysis (10), report editing |
| José Maria Zuzarte Reis | correlation structure (11), normal-based classifiers, Box's M and Fisher (31) |
| Mariana Serra | distributions and transformation (12), outliers (13), k-NN and Naive Bayes (31, 32) |
| Miguel Azevedo | PCA and robust PCA (20), CCA (21), principal variables (22) |
| Maria Eduarda Cunha | validation design and pipelines (30), model choice, costs and test (40), class maps (41), split robustness (42) |

## Data

W. N. Street, W. H. Wolberg and O. L. Mangasarian (1993). Breast Cancer Wisconsin (Diagnostic). UCI Machine Learning Repository, https://doi.org/10.24432/C5DW2B.
