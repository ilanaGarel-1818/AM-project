# Methodological decisions

Internal working document of the group (not part of the submission). For each choice: what we did, the alternatives, why, and the cost. Every number comes from `tables/` after `run_all.R`.

Sources: course slides (Ch. 1–5, CCA I–IV), practical-class exercises, Labs, and Johnson & Wichern, 6th ed. (J&W). Methods outside these are marked **extension**.

---

## 1. Data, split, validation

**D0. Malignant is the positive class.** Recall = share of malignant tumours detected. A missed cancer is the costlier error (D18).

**D1. One stratified 70/30 split (seed 2026): 399 training (149 M, 250 B), 170 test (63 M, 107 B).**
- All exploration, every estimated parameter and every model choice use the training set only. The test set is used once (R/40).
- Cost: with 63 malignant test tumours, one error changes test recall by 1.6 points.

**D2. Stratified 5-fold CV repeated 10 times, with the same folds for all models (`data/cv_folds.rds`).**
- k = 5 and the repetition of the partition follow the course notes.
- With the same folds everywhere, differences between models do not come from different partitions.
- The 10 repetitions reuse the same 399 tumours. Their sd measures the dependence on the partition, not the uncertainty of the estimate.

**D3. The whole pipeline (transformation, standardisation, PCA, variable selection, classifier) is refitted inside each fold.** This avoids leakage.
- APER < leave-one-out ≈ CV (J&W 11.4). For example, QDA on transformed data: 2.0% < 6.0% ≈ 6.3%.

**D4. Measures.** AUC to compare models, because it does not depend on a threshold. Recall, specificity, precision, F1 and accuracy are reported at the chosen threshold.

## 2. Preliminary analysis

**D5. "Core" set of 24 variables (no perimeter, no area) wherever a covariance matrix is inverted for testing or interpretation** (Mahalanobis, Box's M, CCA, Fisher's coefficients).
- Perimeter and area are geometric functions of the radius of the same contour. r(radius_mean, perimeter_mean) = 0.998, and there are 21 pairs with |r| > 0.9.
- Condition number, defined as √(λmax/λmin) of R: 319 with all 30 variables, 36 with the 24 core ones. The smallest eigenvalue is 0.00013. VIF of perimeter_mean = 3927 (R² = 0.9997).
- VIF and condition number are elementary extensions of the eigenvalue analysis (Matrix Algebra notes).
- For classification, `core_yj` (24 variables) and `full_yj` (30) are compared by CV: AUC 0.988 vs 0.990.

**D6. Robust Yeo-Johnson transformation** (Raymaekers & Rousseeuw, 2024; **extension**, cited in the Ch. 5 bibliography). It is compared with the original scale by CV.
- *Why transform:* 23/30 variables have |skewness| > 1, and Shapiro-Wilk rejects normality in 26/30 variables (M) and 21/30 (B).
- *Why Yeo-Johnson:* power transformations are not invariant to location and scale, so each variable is first standardised robustly (median and a MAD-type scale). After this, about half of the values are negative (49.9%, `tab_yj_checks`); without standardisation the estimated λ reaches −280. Box-Cox (J&W 4.8) needs positive values; Yeo-Johnson accepts any real value. λ is estimated robustly.
- *What happens to the zeros* (concavity and concave points: 11 benign tumours in training, 13 in total): they become the lowest standardised values. For concavity_mean they sit at −1.79, next to the smallest non-zero value (−1.77); the largest gap is in concave_points_se (−3.32 vs −2.43). There is no isolated cluster, unlike with log(x + c).
- *Effect on the marginals:* no variable keeps |skewness| > 1 (maximum 0.58). Shapiro-Wilk rejections fall to 9 (M) and 15 (B).
- *Effect on multivariate normality (χ² Q-Q, 24 variables):* the two indicators disagree.
  - The Q-Q correlation improves for B (0.81 → 0.95) but not for M (0.90 → 0.88).
  - The number of d² above the 97.5% quantile does not fall: M 14 → 10, B 22 → 25, against 3.7 and 6.3 expected under normality.
  - Reading: the centre of the distribution becomes more normal, but the tails stay heavy. The data are not multivariate normal even after the transformation.
- *Effect on classification:* better for LDA (0.987 → 0.990), robust LDA (0.951 → 0.986) and logistic (0.942 → 0.954); worse for QDA (0.988 → 0.977).

**D7. Outliers are identified, not removed; robust methods are evaluated as the alternative** (Ch. 3).
- *Mahalanobis within each class, classical vs MCD (75%), at the χ² 97.5% cut-off.* The two variable sets have different roles and are not given equal weight.
  - **24 core variables (diagnostic of the tails).** Same variables as the Q-Q plot in D6.
    - classical distances flag 10 M and 25 B; robust distances flag 29 M and 56 B (22% of the benign tumours); normality would predict 3.7 and 6.3.
    - All classical flags are also robust flags (masking).
    - With 22% of the benign tumours beyond the cut-off, the cut-off cannot be read as an outlier rule. These counts describe how heavy the tails are (consistent with D6), not which tumours are anomalous.
  - **8 core mean variables (list of tumours to review).** Lower dimension, one value per feature of the typical nucleus, so a flagged tumour can be checked feature by feature (`tab_outliers_top10`): classical 8 M and 17 B, robust 16 M and 23 B.
- *ROBPCA outlier map* (30 transformed variables): k = 4, chosen by ROBPCA's 80%-of-robust-variance rule, which coincides with the classical 80% rule. It finds 3 M + 5 B bad leverage points, 4 M + 3 B good leverage points and 11 M + 25 B orthogonal outliers.
- *Review list (column `flag_review` in `tab_outlier_flags_all`):* robust flag on the 8 mean variables **or** bad leverage in ROBPCA. 43 tumours (18 M, 25 B; 10.8% of training). 39 come from the mean-variable flag and 4 only from bad leverage. This list, not the 24-variable count, is the one used in D20.
- *Why keep them:* the notes advise against removal ("assume it is a genuine data point and rethink the model"). Atypical benign or malignant tumours are the cases the rule must face.
- *Result:* robust LDA/QDA and ROBPCA are not better than the classical versions in CV.

**D8. LDA vs QDA is decided by CV, not by Box's M** (J&W 6.6, a recommended-book method).
- Box's M on the 24 core transformed variables: χ² = 1299, 300 df, p ≈ 3·10⁻¹²⁴.
- Box's M is very sensitive to non-normality (D6) and to large n.
- QDA estimates 2 × 465 covariance parameters with 30 variables, from 149 and 250 tumours. CV: LDA ≥ QDA on every transformed or reduced dataset.

## 3. Dimension reduction

**D9. PCA on the correlation matrix of the transformed training data.**
- *Why the correlation matrix:* the units differ (area ~10³, smoothness ~10⁻¹).
- *Course criteria:*
  - elbow of the scree plot: 3 (74.8%);
  - 80% of the variance: 4 (81.0%);
  - eigenvalue above the mean (= 1): 6;
  - 90% of the variance: 6 (90.3%).
- These criteria only **define the candidates** k = 3, 4, 6. The final k = 6 comes from the CV of the classifiers, a supervised criterion that is not one of the variance criteria.
- *Interpretation (loadings and correlations, Ch. 3):*
  - PC1 (45.8%): all variables positive; an index of size and irregularity; AUC 0.968.
  - PC2 (18.9%): contour complexity (fractal dimension) vs size; AUC 0.62.
  - PC3 (10.2%): variability between nuclei (se block); AUC 0.51.
  - PC4: texture. PC5–PC6: symmetry and smoothness.
- *Variance is not separation:* PC2–PC3 have a lot of variance and little diagnostic value, while PC5–PC6 have little variance and are needed (LDA AUC: k = 4 → 0.987, k = 6 → 0.993).

**D10. ROBPCA as a check.**
- The first 4 loading vectors coincide with the classical ones (|cos| 0.98–1.00). PC5–PC6 rotate inside their plane (|cos| ≈ 0.8), because their eigenvalues 1.57 and 1.20 are close.
- Same CV AUC as classical PCA, so classical PCA is kept.

**D11. CCA between blocks of summaries** (CCA I–IV; J&W 10.6). 8 core features per block, transformed.
- *mean vs se:* ρ₁ = 0.946 (a concavity factor) and ρ₂ = 0.845 (a size factor). The mean block explains 55% of the variance of the se block.
- *mean vs worst:* ρ₁ = 0.989, and all 8 canonical correlations are ≥ 0.64. The two blocks are almost redundant.
  - Taken alone, the worst variables are slightly more discriminant (best univariate AUC 0.979 vs 0.960).
  - With the same classifier, the two blocks are equivalent (LDA: mean 0.986, worst 0.985). No claim that "the worst nuclei carry the signal".
- *CCA with the class indicator:* ρ = 0.878, and the coefficient vector has |cos| = 1.000 with Fisher's direction. Discriminant analysis is a special case of CCA.
- CCA is used to understand the structure, not as classifier input.

**D12. Principal variables (80%).**
- *Method:* forward selection of the original variables that maximise tr(R·S R_SS⁻¹ R_S·)/p, stopped at 80%. It is **inspired by** the validation of variable subsets against the PCs (Cadima & Jolliffe, Ch. 3), used here as a selection rule. Unsupervised.
- *Result:* 6 variables explain 81.4% of the variance (6 PCs: 90.3%):
  - concave_points_mean (AUC 0.960)
  - fractal_dimension_mean (0.523)
  - texture_se (0.539)
  - texture_worst (0.772)
  - symmetry_worst (0.710)
  - area_se (0.929)
- Two of the six barely discriminate alone. They were chosen for variance, not for the diagnosis ("variance is not separation").
- *Stability:* the first 4 are chosen in 100% of the CV folds.
- *Classification:* LDA, CV AUC 0.991. It is an interpretable alternative to the 6 PCs. It is **not cheaper to measure**: all 30 features come from the same traced contour.

**D13. No factor analysis.** It is not in the course slides, and a trial produced Heywood cases (near-duplicate variables).

## 4. Classification

**D14. Classifiers:** LDA, QDA, Naive Bayes (normal and kernel), k-NN (course); logistic regression (J&W 11.7, recommended book); robust LDA/QDA with MCD (mentioned in Ch. 5, rrcov).
- With 2 classes, Fisher's method gives one direction, the LDA one, and its midpoint rule differs from LDA only in the cut-off. As a classifier it is LDA, so it is used only to interpret. The interpretation uses the correlations with the score, not the coefficients: radius_worst has coefficient −0.65 but correlation +0.87.
- Logistic regression gives "fitted probabilities 0 or 1" warnings in all 50 folds with 30 variables. Under (quasi-)complete separation the maximum-likelihood estimate does not exist. The poor result (AUC 0.94–0.95) refers to **unpenalised maximum likelihood on these data**, not to logistic regression in general.
- Robust QDA with 30 variables: a fold has about 119 malignant tumours, and the MCD keeps only part of them to estimate a 30×30 matrix. The weaker results (AUC 0.959 / 0.969) may come from estimation instability rather than from robustness itself.

**D15. Priors = training proportions (0.373 M).** These are the proportions of a referral population. In screening, prevalence and precision would be lower.

**D16. Hyper-parameters chosen inside each fit.**
- k-NN: odd k from 1 to 31 by leave-one-out on the training part, with standardised inputs.
- Kernel Naive Bayes: Silverman bandwidth.

**D17. Model choice by CV.**
- *Stages:* A is the best with all variables; B is the best after reduction.
- *Rule:*
  1. Take the highest mean AUC.
  2. Models within 1 sd (over the repetitions) are treated as equivalent.
  3. Among them, prefer fewer variables, then the simpler classifier, then classical preprocessing.
- *Caveat:* that sd only measures partition variability (sd = 0.0006 for B), so the rule is close to taking the maximum.
- *Sensitivity:* the choice is the same for fixed tolerances of 0.002 and 0.005. With 0.01, B would become LDA on 3 PCs (AUC 0.983) (`tab_choice_vs_tolerance`).
- *Choice:* A = LDA on the 30 transformed variables (0.990). B = LDA on 6 PCs (0.993).
- *Claim we make:* **6 components lose nothing compared with 30 variables.** We do not claim "B is better": the AUC difference is 0.003; the 9/10 repetitions use the same tumours; on the test set the difference is 2 tumours, with overlapping intervals.

**D18. Threshold: the ECM rule with one cost ratio for both models.**
- *Rule:* P(M|x) ≥ 1/(1 + r), with r = c(B|M)/c(M|B).
- r belongs to the clinical problem, not to the classifier, so the same r is used for A and B.
- *Where r = 3 comes from:* costs are not known. We take the smallest r in the grid for which **model B** reaches a CV recall of 0.95: **r = 3** (threshold 0.25). The value is therefore derived from B, and then applied unchanged to A. It is a threshold chosen under a recall constraint; in ECM terms it reads "a missed cancer costs as much as 3 false alarms". It is not an estimate of real costs; the table below shows what changes for other values.
- *Operating points for both models* (`tab_operating_points`; CV over 10 × 5 folds, test once):

| Model | r | Threshold | CV recall | CV spec. | Test missed (of 63) | Test false alarms (of 107) |
|---|---|---|---|---|---|---|
| A | 1 | 0.50 | 0.903 | 0.974 | 6 | 0 |
| A | 3 | 0.25 | 0.938 | 0.958 | 3 | 2 |
| A | 10 | 0.091 | 0.964 | 0.933 | 3 | 5 |
| B | 1 | 0.50 | 0.928 | 0.991 | 5 | 0 |
| B | 3 | 0.25 | 0.958 | 0.955 | 1 | 5 |
| B | 10 | 0.091 | 0.981 | 0.891 | 1 | 11 |

- Raising r trades specificity for recall in both models. The choice of r is the researcher's (or the clinician's); the full table for r = 1…20 is in `tab_cost_ratio_tradeoff`.

**D19. The test set is used once.**
- Confidence intervals: Clopper-Pearson (exact binomial) for proportions and DeLong for the AUC (**extensions**, outside the course material).
- At r = 3:
  - A: recall 60/63 = 0.952 [0.867, 0.990], specificity 105/107 = 0.981, AUC 0.995.
  - B: recall 62/63 = 0.984 [0.915, 1.000], specificity 102/107 = 0.953, AUC 0.998.
- With the same threshold, B detects 2 more cancers and raises 3 more false alarms. At r = 1, both have specificity 1.000 and miss 6 (A) and 5 (B) cancers.
- CV and test agree.

**D20. Class maps** (Ch. 5, Lab 4; classmap). They agree with B on 100% of the test tumours.
- Test (r = 1): 5 errors, all malignant tumours called benign. Four are borderline (PAC 0.50–0.62); one has PAC 0.93 (patient 855167) and is the only error left at r = 3.
- Training (in-sample, threshold 0.5): 11 misclassified. **4 of the 11 are on the review list of D7** (`flag_review`: robust flag on the 8 mean variables or ROBPCA bad leverage); all 4 enter through the mean-variable flag (`tab_classmap_vs_outliers`). For reference, the review list holds 10.8% of the training tumours.
- Patient 881094802 is misclassified and far from its own class. It is an orthogonal outlier and is flagged on the 24 variables, but it is not on the review list.

**D21. Dependence on the split: 50 stratified 70/30 splits, same r = 3 for both models.**
- Median (5%–95%):
  - A: AUC 0.993, recall 0.952 (0.889–0.993), specificity 0.972.
  - B: AUC 0.996, recall 0.984 (0.937–1.000), specificity 0.953.
- At the same r, B trades specificity for recall.
- The official split is typical. This is a description of variability, not a formal test.
- `tab_split_robustness_summary` also counts the splits where B's AUC is ≥ A's (42/50). The splits share most of their tumours, so this count is not independent evidence. It is a description of the split study and is not used in the conclusions.

## 5. Limitations
- The classes are not multivariate normal even after transformation.
- More than 100 models were compared on the same CV, so there is a selection effect. The test set and the split study mitigate it; nested CV is future work.
- The priors and the precision correspond to a referral population.
- The 95% recall target replaces real costs.
- There is one image per tumour, the contours were traced by an operator, and the data come from a single centre.
