# =============================================================================
# THESIS — Gut Microbiome NCD Pipeline
# Mathilde Paumier
#
# =============================================================================
# SCRIPT 4 — ML TRAINING: RF (ranger) + SVM-RBF (e1071) + Elastic Net (SIAMCAT)
# LODO | Cross-disease classification: CRC vs T2D vs ACVD vs Control
#
# NEW (session 29/07): comparison of 3 data preparation levels, in addition to
# the existing RF/SVM/EN comparison:
#
#   [A] no_covar    : microbial signal only (CLR), no clinical covariates
#   [B] covar       : + clinical covariates (age, gender, BMI)
#   [C] covar_batch : + clinical covariates + batch correction (study)
#
# Rationale for the method chosen for [C]:
#   In this LODO design, disease and study are structurally confounded
#   (each disease group mainly comes from its own cohorts -> see Script 2,
#   where batch correction was previously excluded for this reason). A
#   classical method such as ComBat/sva, which learns correction parameters
#   from batches observed in the training set, cannot correct test studies
#   in LODO because they are almost always unseen at training time.
#   -> Selected solution: per-study mean-centering in CLR space, calculated
#      INDEPENDENTLY on the training and test sets.
#      Advantages:
#        - applies to an unseen study (does not need to be learned from train;
#          only its own mean is used)
#        - label-blind: calculated only from features, with no train/test or
#          label leakage
#        - each curatedMetagenomicData study contains cases AND controls
#          -> centering by study removes the mean technical/study effect
#             while preserving the within-study case/control difference,
#             which is the diagnostic signal of interest
#      This is a simplified version of ComBat (without empirical Bayes
#      shrinkage), consistent with approaches used in multi-cohort microbiome
#      meta-analyses (see Wirbel et al. 2019 discussion of cohort effects).
#      Acknowledged limitation: if a test study has very few samples, its own
#      mean estimate may be noisy -> a minimum threshold is applied (n >= 3);
#      otherwise the study is left uncorrected (logged).
#
# NEW (session 13/08): S4.7c - sensitivity analysis of the top-N threshold
#   used to define "consistent" biomarkers. Motivation: avoid selecting TOP_N
#   a posteriori based on the obtained result (data dredging). Instead,
#   several N values are tested and the number of shared RF∩EN features
#   observed is compared with the number expected BY CHANCE if RF and EN
#   ranked features independently (approximately N^2 / n_taxa_total).
#   This provides a robustness argument for the thesis rather than relying
#   on a single unjustified number. It does NOT affect the main threshold
#   (TOP_N = 30, S4.7) used for downstream analyses (Script 5) — it is a
#   complementary robustness check, not a replacement.
#
# Fred's feedback already addressed (unchanged):
#   [1] CLR applied WITHIN each LODO fold (train only) — no leakage
#   [2] Bootstrap CI for each AUROC
#   [3] Class balance checked and handled using class weights
#   [4] Feature importance consistency assessed across the 3 folds
#   [5] Clinical covariates (age, gender, BMI) train-only, excluded from
#       biomarker consistency analysis
#
# Depends on: 03_X_ml.rds | 03_y_ml.rds | 03_meta_ml.rds |
#             03_lodo_folds_disease.rds
#             (meta must contain a "study_name" column for batch correction)
# Outputs:   04_lodo_results_[scenario].rds
#            04_auroc_summary_all_scenarios.csv
#            04_[rf|en]_importance_[scenario].rds
#            04_[rf|en]_feature_consistency_[scenario].csv
#            04_shared_biomarker_candidates_[scenario].csv
#            04_topn_sensitivity_analysis.csv                 (NEW)
#            figures/ML/S4.7c_topn_sensitivity.png             (NEW)
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Packages
# -----------------------------------------------------------------------------

pkgs_cran <- c("dplyr", "tidyr", "stringr", "ggplot2",
               "ranger", "e1071", "pROC", "patchwork", "scales",
               "RColorBrewer", "compositions", "caret")

for (p in pkgs_cran) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("SIAMCAT", quietly = TRUE))
  BiocManager::install("SIAMCAT", ask = FALSE)
library(SIAMCAT)

output_dir  <- "data/processed"
figures_dir <- "figures/ML"
models_dir  <- "models"

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(models_dir,  recursive = TRUE, showWarnings = FALSE)

cat("=== SCRIPT 4: ML Training — RF + SVM-RBF + Elastic Net | LODO ===\n")
cat("=== 3 scenarios: no_covar / covar / covar_batch                ===\n\n")


# -----------------------------------------------------------------------------
# S4.1 — LOAD DATA FROM SCRIPT 3
# -----------------------------------------------------------------------------

cat("=== S4.1: Loading ML inputs from Script 3 ===\n")

X          <- readRDS(file.path(output_dir, "03_X_ml.rds"))
y          <- readRDS(file.path(output_dir, "03_y_ml.rds"))
meta       <- readRDS(file.path(output_dir, "03_meta_ml.rds"))
lodo_folds <- readRDS(file.path(output_dir, "03_lodo_folds_disease.rds"))

cat(sprintf("Feature matrix (pre-CLR): %d samples x %d features\n", nrow(X), ncol(X)))
cat(sprintf("Target vector            : %d samples | classes: %s\n",
            length(y), paste(levels(y), collapse = ", ")))
cat(sprintf("LODO folds               : %d\n\n", length(lodo_folds)))

# Sanity check: clinical covariates present in meta
stopifnot(all(c("age", "gender", "BMI") %in% colnames(meta)))
cat(sprintf("Clinical covariates available: age (%.1f%% NA), gender (%.1f%% NA), BMI (%.1f%% NA)\n\n",
            100 * mean(is.na(meta$age)),
            100 * mean(is.na(meta$gender)),
            100 * mean(is.na(meta$BMI))))

# NEW: sanity check batch column (study)
BATCH_COL <- "study_name"
if (!BATCH_COL %in% colnames(meta)) {
  stop(sprintf(
    "Batch column '%s' is missing from meta. Adapt BATCH_COL to the exact study column name (e.g., 'study_name', 'dataset_name').",
    BATCH_COL
  ))
}
cat(sprintf("Batch column used: '%s' (%d distinct studies)\n\n",
            BATCH_COL, dplyr::n_distinct(meta[[BATCH_COL]])))


# -----------------------------------------------------------------------------
# S4.2 — CLR TRANSFORMATION FUNCTIONS (applied per fold)
# -----------------------------------------------------------------------------

cat("=== S4.2: CLR transformation functions (applied inside each fold) ===\n")

# CLR fit on TRAIN set only — no leakage
# Pseudocount = half-minimum of nonzero values per sample (Gloor et al. 2017)

clr_transform_train <- function(X_train) {
  result <- apply(X_train, 1, function(x) {
    min_nz <- min(x[x > 0], na.rm = TRUE)
    pseudo <- min_nz / 2
    x_ps   <- x + pseudo
    log(x_ps / exp(mean(log(x_ps))))
  })
  t(result)  # back to samples x taxa
}

clr_transform_test <- function(X_test, X_train_ref) {
  # Per-sample pseudocount is sample-specific — no train information leaks
  clr_transform_train(X_test)
}

cat("CLR functions defined (per-sample pseudocount, applied inside fold).\n\n")


# -----------------------------------------------------------------------------
# NEW — S4.2b: BATCH CORRECTION FUNCTION (per-study mean-centering)
# -----------------------------------------------------------------------------

cat("=== S4.2b: Batch correction function (per-study centering in CLR space) ===\n")

# Applied INDEPENDENTLY to train and test (see rationale at the top of the
# script). It does not require the study to have been seen previously: each
# study is re-centered on its OWN mean, calculated only from the samples in
# the dataset passed to the function (label-blind).
#
# Threshold: a study with < MIN_BATCH_N samples has a mean that is too
# unstable to be estimated reliably -> left uncorrected (logged).

MIN_BATCH_N <- 3

batch_center_by_study <- function(X_clr, study_ids, context_label = "") {
  
  X_centered <- X_clr
  studies    <- unique(study_ids)
  
  n_corrected <- 0
  n_skipped   <- 0
  
  for (s in studies) {
    idx <- which(study_ids == s)
    
    if (length(idx) >= MIN_BATCH_N) {
      study_mean            <- colMeans(X_clr[idx, , drop = FALSE])
      X_centered[idx, ]      <- sweep(X_clr[idx, , drop = FALSE], 2, study_mean, "-")
      n_corrected            <- n_corrected + 1
    } else {
      n_skipped <- n_skipped + 1
      cat(sprintf("    [Batch%s] Study '%s': n=%d (< %d) — left uncorrected.\n",
                  context_label, s, length(idx), MIN_BATCH_N))
    }
  }
  
  cat(sprintf("    [Batch%s] %d study/studies corrected, %d left unchanged.\n",
              context_label, n_corrected, n_skipped))
  
  X_centered
}

cat("Batch correction function defined (per-study centering, train/test independent).\n\n")


# -----------------------------------------------------------------------------
# S4.3 — CLASS BALANCE CHECK
# -----------------------------------------------------------------------------

cat("=== S4.3: Class balance check ===\n")

disease_groups <- c("CRC", "T2D", "ACVD")

cat("Overall class distribution:\n")
print(table(meta$y_label))

cat("\nCase/Control ratio per disease group:\n")
balance_df <- meta |>
  dplyr::filter(y_label != "Control" | disease_group_assigned %in% disease_groups) |>
  dplyr::group_by(disease_group_assigned) |>
  dplyr::summarise(
    n_cases    = sum(y_label != "Control"),
    n_controls = sum(y_label == "Control"),
    ratio      = round(n_cases / n_controls, 2),
    .groups    = "drop"
  )
print(balance_df)

imbalanced <- balance_df |>
  dplyr::filter(ratio < 0.5 | ratio > 2.0)

if (nrow(imbalanced) > 0) {
  cat("\nWARNING: Imbalanced disease groups detected:\n")
  print(imbalanced)
  cat(">> Class weights will be applied in RF, SVM and Elastic Net.\n\n")
} else {
  cat("\nOK: Class balance acceptable across all disease groups.\n")
  cat(">> Class weights applied as a precaution regardless.\n\n")
}

USE_CLASS_WEIGHTS <- TRUE

write.csv(balance_df,
          file.path(output_dir, "04_class_balance.csv"),
          row.names = FALSE)

# -----------------------------------------------------------------------------
# Confusion matrix function
# -----------------------------------------------------------------------------

compute_confusion_matrix <- function(probabilities, true_labels, threshold = 0.5) {
  
  predicted_labels <- ifelse(probabilities >= threshold,
                             "Case",
                             "Control")
  
  predicted_labels <- factor(predicted_labels,
                             levels = c("Case", "Control"))
  
  true_labels <- factor(true_labels,
                        levels = c("Case", "Control"))
  
  cm <- caret::confusionMatrix(
    predicted_labels,
    true_labels,
    positive = "Case"
  )
  
  return(cm)
}

# Non-microbial feature names, excluded from biomarker consistency analysis (S4.7)
CLINICAL_COVARS <- c("age", "gender", "BMI")


# -----------------------------------------------------------------------------
# NEW — S4.4: SCENARIOS + TRAINING FUNCTION BY FOLD/SCENARIO
# -----------------------------------------------------------------------------

cat("=== S4.4: Definition of scenarios ===\n")

SCENARIOS <- list(
  no_covar    = list(use_covar = FALSE, batch_correct = FALSE,
                     label = "Microbial signal only (no covariates)"),
  covar       = list(use_covar = TRUE,  batch_correct = FALSE,
                     label = "+ clinical covariates (age, gender, BMI)"),
  covar_batch = list(use_covar = TRUE,  batch_correct = TRUE,
                     label = "+ clinical covariates + batch correction (study)")
)

for (s in names(SCENARIOS)) cat(sprintf("  [%s] %s\n", s, SCENARIOS[[s]]$label))
cat("\n")

# run_lodo_fold() encapsulates everything previously done directly in the
# S4.4 loop: split, covariates (conditional), CLR, batch correction
# (conditional), class weights, scaling, then RF / SVM / EN training.
# Returns a list: $result (metrics for lodo_results), $rf_imp, $en_imp
# (importance data.frames, NULL if unavailable).

run_lodo_fold <- function(fold_name, fold, scenario_name, use_covar, batch_correct) {
  
  dg_test <- fold$disease_left_out
  cat(sprintf("--- [%s] Fold: Train %s -> Test %s ---\n",
              scenario_name,
              paste(setdiff(disease_groups, dg_test), collapse = " + "),
              dg_test))
  
  set.seed(42)
  
  # ---- Split ---------------------------------------------------------------
  idx_train <- fold$train_idx
  idx_test  <- fold$test_idx
  
  X_train_raw <- X[idx_train, , drop = FALSE]
  X_test_raw  <- X[idx_test,  , drop = FALSE]
  
  y_train_full <- y[idx_train]
  y_test_full  <- y[idx_test]
  
  # ---- Clinical covariates: train-only imputation, no leakage --------------
  clin_train <- meta[idx_train, CLINICAL_COVARS]
  clin_test  <- meta[idx_test, CLINICAL_COVARS]
  
  age_median  <- median(clin_train$age, na.rm = TRUE)
  bmi_median  <- median(clin_train$BMI, na.rm = TRUE)
  gender_mode <- names(sort(table(clin_train$gender), decreasing = TRUE))[1]
  
  clin_train$age[is.na(clin_train$age)]       <- age_median
  clin_train$BMI[is.na(clin_train$BMI)]       <- bmi_median
  clin_train$gender[is.na(clin_train$gender)] <- gender_mode
  
  clin_test$age[is.na(clin_test$age)]       <- age_median
  clin_test$BMI[is.na(clin_test$BMI)]       <- bmi_median
  clin_test$gender[is.na(clin_test$gender)] <- gender_mode
  
  clin_train$gender <- factor(clin_train$gender)
  clin_test$gender  <- factor(clin_test$gender, levels = levels(clin_train$gender))
  
  if (use_covar) {
    cat("  Clinical covariates (age, gender, BMI): ENABLED for this scenario.\n")
  } else {
    cat("  Clinical covariates: DISABLED for this scenario (microbial signal only).\n")
  }
  
  # ---- CLR inside fold -------------------------------------------------------
  X_train_clr <- clr_transform_train(X_train_raw)
  X_test_clr  <- clr_transform_test(X_test_raw, X_train_raw)
  
  # ---- NEW: batch correction (conditional, train and test independently)
  if (batch_correct) {
    cat("  [Batch] Per-study correction (CLR centering), train and test independently...\n")
    study_train <- meta[[BATCH_COL]][idx_train]
    study_test  <- meta[[BATCH_COL]][idx_test]
    
    X_train_clr <- batch_center_by_study(X_train_clr, study_train, context_label = "-train")
    X_test_clr  <- batch_center_by_study(X_test_clr,  study_test,  context_label = "-test")
  }
  
  # ---- Binary labels -------------------------------------------------------
  y_train_bin <- ifelse(y_train_full == "Control", "Control", "Case")
  y_test_bin  <- ifelse(y_test_full  == dg_test,   "Case",    "Control")
  
  # Keep only held-out disease OR Control in test set
  test_keep  <- y_test_full %in% c(dg_test, "Control")
  X_test_clr <- X_test_clr[test_keep, , drop = FALSE]
  y_test_bin <- y_test_bin[test_keep]
  clin_test  <- clin_test[test_keep, , drop = FALSE]
  
  cat(sprintf("  Train: %d samples (%d Case / %d Control) | Test: %d samples (%d Case / %d Control)\n",
              length(y_train_bin), sum(y_train_bin == "Case"), sum(y_train_bin == "Control"),
              length(y_test_bin),  sum(y_test_bin  == "Case"), sum(y_test_bin  == "Control")))
  
  # ---- Class weights ---------------------------------------------------------
  n_case <- sum(y_train_bin == "Case")
  n_ctrl <- sum(y_train_bin == "Control")
  w_case <- (n_case + n_ctrl) / (2 * n_case)
  w_ctrl <- (n_case + n_ctrl) / (2 * n_ctrl)
  sample_weights <- ifelse(y_train_bin == "Case", w_case, w_ctrl)
  
  # ---- Scaling for Elastic Net and SVM (fit on train only) --------------------
  train_means <- colMeans(X_train_clr)
  train_sds   <- apply(X_train_clr, 2, sd)
  train_sds[train_sds == 0] <- 1
  
  X_train_scaled <- scale(X_train_clr, center = train_means, scale = train_sds)
  X_test_scaled  <- scale(X_test_clr,  center = train_means, scale = train_sds)
  
  # ---- Fix illegal column names for ranger/svm formula interface -------------
  colnames(X_train_clr)    <- make.names(colnames(X_train_clr))
  colnames(X_test_clr)     <- make.names(colnames(X_test_clr))
  colnames(X_train_scaled) <- make.names(colnames(X_train_scaled))
  colnames(X_test_scaled)  <- make.names(colnames(X_test_scaled))
  
  # ==========================================================================
  # MODEL 1: Random Forest (ranger)
  # ==========================================================================
  
  cat("  [RF] Training Random Forest (ranger)...\n")
  
  train_df_rf <- as.data.frame(X_train_clr)
  test_df_rf  <- as.data.frame(X_test_clr)
  
  if (use_covar) {
    train_df_rf$age    <- clin_train$age
    train_df_rf$gender <- clin_train$gender
    train_df_rf$BMI    <- clin_train$BMI
    
    test_df_rf$age    <- clin_test$age
    test_df_rf$gender <- clin_test$gender
    test_df_rf$BMI    <- clin_test$BMI
  }
  
  train_df_rf$label <- factor(y_train_bin, levels = c("Case", "Control"))
  
  rf_model <- ranger::ranger(
    formula       = label ~ .,
    data          = train_df_rf,
    num.trees     = 1000,
    mtry          = floor(sqrt(ncol(X_train_clr))),
    min.node.size = 5,
    importance    = "permutation",
    case.weights  = sample_weights,
    probability   = TRUE,
    seed          = 42
  )
  
  rf_pred      <- predict(rf_model, data = test_df_rf)$predictions
  rf_prob_case <- rf_pred[, "Case"]
  
  rf_roc <- pROC::roc(
    response  = y_test_bin,
    predictor = rf_prob_case,
    levels    = c("Control", "Case"),
    direction = "<",
    quiet     = TRUE
  )
  rf_auroc <- as.numeric(pROC::auc(rf_roc))
  
  rf_cm <- compute_confusion_matrix(rf_prob_case, y_test_bin, threshold = 0.5)
  
  rf_ci <- pROC::ci.auc(rf_roc, method = "bootstrap", boot.n = 1000, conf.level = 0.95)
  
  cat(sprintf("  [RF] AUROC = %.3f (95%% CI: %.3f - %.3f)\n",
              rf_auroc, rf_ci[1], rf_ci[3]))
  
  rf_imp_raw <- data.frame(
    feature        = names(rf_model$variable.importance),
    importance     = rf_model$variable.importance,
    fold           = fold_name,
    scenario       = scenario_name,
    disease_tested = dg_test
  ) |> dplyr::arrange(dplyr::desc(importance))
  
  rf_imp <- rf_imp_raw |> dplyr::filter(!feature %in% CLINICAL_COVARS)
  
  saveRDS(rf_model,
          file.path(models_dir, sprintf("04_rf_%s_%s.rds", scenario_name, fold_name)))
  
  # ==========================================================================
  # MODEL 2: Support Vector Machine — RBF kernel (e1071)
  # ==========================================================================
  
  cat("  [SVM] Training SVM (RBF kernel, e1071)...\n")
  
  X_train_svm <- X_train_scaled
  X_test_svm  <- X_test_scaled
  
  if (use_covar) {
    age_mean_svm <- mean(clin_train$age)
    age_sd_svm   <- sd(clin_train$age); if (age_sd_svm == 0) age_sd_svm <- 1
    bmi_mean_svm <- mean(clin_train$BMI)
    bmi_sd_svm   <- sd(clin_train$BMI); if (bmi_sd_svm == 0) bmi_sd_svm <- 1
    
    gender_train_num <- as.numeric(clin_train$gender) - 1
    gender_test_num  <- as.numeric(clin_test$gender)  - 1
    
    X_train_svm <- cbind(
      X_train_scaled,
      age    = (clin_train$age - age_mean_svm) / age_sd_svm,
      BMI    = (clin_train$BMI - bmi_mean_svm) / bmi_sd_svm,
      gender = gender_train_num
    )
    X_test_svm <- cbind(
      X_test_scaled,
      age    = (clin_test$age - age_mean_svm) / age_sd_svm,
      BMI    = (clin_test$BMI - bmi_mean_svm) / bmi_sd_svm,
      gender = gender_test_num
    )
  }
  
  y_train_svm <- factor(y_train_bin, levels = c("Case", "Control"))
  svm_class_weights <- c(Case = w_case, Control = w_ctrl)
  
  svm_tune <- e1071::tune(
    e1071::svm,
    train.x       = X_train_svm,
    train.y       = y_train_svm,
    kernel        = "radial",
    probability   = TRUE,
    class.weights = svm_class_weights,
    ranges        = list(
      cost  = c(0.1, 1, 10),
      gamma = c(0.001, 0.01, 0.1)
    ),
    tunecontrol = e1071::tune.control(cross = 5)
  )
  
  cat(sprintf("  [SVM] Best parameters: cost = %s | gamma = %s\n",
              svm_tune$best.parameters$cost, svm_tune$best.parameters$gamma))
  
  svm_model <- svm_tune$best.model
  
  svm_pred_raw  <- predict(svm_model, newdata = X_test_svm, probability = TRUE)
  svm_prob_all  <- attr(svm_pred_raw, "probabilities")
  svm_prob_case <- svm_prob_all[, "Case"]
  
  svm_roc <- pROC::roc(
    response  = y_test_bin,
    predictor = svm_prob_case,
    levels    = c("Control", "Case"),
    direction = "<",
    quiet     = TRUE
  )
  svm_auroc <- as.numeric(pROC::auc(svm_roc))
  
  svm_cm <- compute_confusion_matrix(svm_prob_case, y_test_bin, threshold = 0.5)
  
  svm_ci <- pROC::ci.auc(svm_roc, method = "bootstrap", boot.n = 1000, conf.level = 0.95)
  
  cat(sprintf("  [SVM] AUROC = %.3f (95%% CI: %.3f - %.3f)\n",
              svm_auroc, svm_ci[1], svm_ci[3]))
  
  saveRDS(svm_model,
          file.path(models_dir, sprintf("04_svm_%s_%s.rds", scenario_name, fold_name)))
  
  # ==========================================================================
  # MODEL 3: Elastic Net (SIAMCAT)
  # ==========================================================================
  
  cat("  [EN] Training Elastic Net (SIAMCAT)...\n")
  
  feat_siamcat         <- t(X_train_scaled)   # taxa x samples
  label_siamcat        <- y_train_bin
  names(label_siamcat) <- rownames(X_train_clr)
  
  meta_train <- clin_train
  rownames(meta_train) <- rownames(X_train_clr)
  
  sc_obj <- tryCatch({
    siamcat(
      feat  = feat_siamcat,
      label = create.label(label   = label_siamcat,
                           case    = "Case",
                           control = "Control"),
      meta  = meta_train
    )
  }, error = function(e) {
    cat(sprintf("  [EN] SIAMCAT object creation failed: %s\n", e$message))
    NULL
  })
  
  en_roc   <- NULL
  en_auroc <- NA
  en_ci    <- c(NA, NA, NA)
  en_imp   <- NULL
  
  if (!is.null(sc_obj)) {
    
    sc_obj <- filter.features(sc_obj, filter.method = "pass", verbose = 0)
    sc_obj <- normalize.features(sc_obj, norm.method = "pass", verbose = 0)
    
    if (use_covar) {
      sc_obj <- add.meta.pred(sc_obj, pred.names = CLINICAL_COVARS, verbose = 0)
    }
    
    sc_obj <- create.data.split(sc_obj, num.folds = 5, num.resamp = 2, verbose = 0)
    
    cat(sprintf("  [EN] Starting train.model at %s...\n", Sys.time()))
    sc_obj <- train.model(sc_obj, method = "enet", verbose = 0)
    cat(sprintf("  [EN] Finished train.model at %s\n", Sys.time()))
    
    feat_test_sc <- t(X_test_scaled)   # taxa x samples
    meta_test    <- clin_test
    rownames(meta_test) <- rownames(X_test_clr)
    
    sc_holdout <- siamcat(
      feat  = feat_test_sc,
      label = create.label(
        label   = setNames(y_test_bin, rownames(X_test_clr)),
        case    = "Case",
        control = "Control"
      ),
      meta = meta_test
    )
    
    sc_holdout <- normalize.features(
      sc_holdout,
      norm.param   = norm_params(sc_obj),
      feature.type = "original",
      verbose      = 0
    )
    
    if (use_covar) {
      sc_holdout <- add.meta.pred(sc_holdout, pred.names = CLINICAL_COVARS, verbose = 0)
    }
    
    sc_pred <- tryCatch({
      make.predictions(
        sc_obj,
        siamcat.holdout   = sc_holdout,
        normalize.holdout = FALSE,
        verbose           = 0
      )
    }, error = function(e) {
      cat(sprintf("  [EN] make.predictions failed: %s\n", e$message))
      NULL
    })
    
    if (!is.null(sc_pred)) {
      
      en_prob_case <- rowMeans(pred_matrix(sc_pred))
      
      en_roc <- pROC::roc(
        response  = y_test_bin,
        predictor = en_prob_case,
        levels    = c("Control", "Case"),
        direction = "<",
        quiet     = TRUE
      )
      en_auroc <- as.numeric(pROC::auc(en_roc))
      
      en_cm <- compute_confusion_matrix(en_prob_case, y_test_bin, threshold = 0.5)
      
      en_ci <- pROC::ci.auc(en_roc, method = "bootstrap", boot.n = 1000, conf.level = 0.95)
      
      cat(sprintf("  [EN] AUROC = %.3f (95%% CI: %.3f - %.3f)\n",
                  en_auroc, en_ci[1], en_ci[3]))
      
      en_weights <- feature_weights(sc_obj)
      en_imp_raw <- data.frame(
        feature        = rownames(en_weights),
        importance     = rowMeans(en_weights),
        fold           = fold_name,
        scenario       = scenario_name,
        disease_tested = dg_test
      ) |> dplyr::arrange(dplyr::desc(abs(importance)))
      
      en_imp <- en_imp_raw |> dplyr::filter(!feature %in% CLINICAL_COVARS)
      
      saveRDS(sc_obj,
              file.path(models_dir, sprintf("04_siamcat_%s_%s.rds", scenario_name, fold_name)))
      
    } else {
      cat("  [EN] Predictions failed — fold skipped for EN.\n")
      en_cm <- NULL
    }
    
  } else {
    cat("  [EN] Skipped due to SIAMCAT object creation error.\n")
    en_cm <- NULL
  }
  
  # ---- Return ----------------------------------------------------------------
  result <- list(
    scenario       = scenario_name,
    disease_tested = dg_test,
    n_train        = length(y_train_bin),
    n_test         = length(y_test_bin),
    n_train_case   = sum(y_train_bin == "Case"),
    n_train_ctrl   = sum(y_train_bin == "Control"),
    n_test_case    = sum(y_test_bin  == "Case"),
    n_test_ctrl    = sum(y_test_bin  == "Control"),
    rf_auroc       = rf_auroc,
    rf_ci_low      = as.numeric(rf_ci[1]),
    rf_ci_high     = as.numeric(rf_ci[3]),
    svm_auroc      = svm_auroc,
    svm_ci_low     = as.numeric(svm_ci[1]),
    svm_ci_high    = as.numeric(svm_ci[3]),
    svm_best_cost  = svm_tune$best.parameters$cost,
    svm_best_gamma = svm_tune$best.parameters$gamma,
    en_auroc       = en_auroc,
    en_ci_low      = as.numeric(en_ci[1]),
    en_ci_high     = as.numeric(en_ci[3]),
    rf_roc         = rf_roc,
    svm_roc        = svm_roc,
    en_roc         = en_roc,
    rf_confusion   = rf_cm$table,
    svm_confusion  = svm_cm$table,
    en_confusion   = if (!is.null(en_cm)) en_cm$table else NULL
  )
  
  cat(sprintf("  [%s | Fold %s] Done.\n\n", scenario_name, fold_name))
  
  list(result = result, rf_imp = rf_imp, en_imp = en_imp)
}


# -----------------------------------------------------------------------------
# S4.4b — MAIN LOOP: SCENARIOS x LODO FOLDS
# -----------------------------------------------------------------------------

cat("=== S4.4b: Running all scenarios x folds ===\n\n")

lodo_results  <- list()  # lodo_results[[scenario]][[fold]]
rf_importance <- list()  # rf_importance[[scenario]][[fold]]
en_importance <- list()  # en_importance[[scenario]][[fold]]

for (scenario_name in names(SCENARIOS)) {
  
  sc <- SCENARIOS[[scenario_name]]
  cat(sprintf("\n############### SCENARIO: %s (%s) ###############\n\n",
              scenario_name, sc$label))
  
  lodo_results[[scenario_name]]  <- list()
  rf_importance[[scenario_name]] <- list()
  en_importance[[scenario_name]] <- list()
  
  for (fold_name in names(lodo_folds)) {
    
    fold <- lodo_folds[[fold_name]]
    
    if (!fold$fold_ok) {
      cat(sprintf("[%s | %s] SKIPPED (invalid fold)\n\n", scenario_name, fold_name))
      next
    }
    
    out <- run_lodo_fold(
      fold_name     = fold_name,
      fold          = fold,
      scenario_name = scenario_name,
      use_covar     = sc$use_covar,
      batch_correct = sc$batch_correct
    )
    
    lodo_results[[scenario_name]][[fold_name]] <- out$result
    
    if (!is.null(out$rf_imp))
      rf_importance[[scenario_name]][[fold_name]] <- out$rf_imp
    
    if (!is.null(out$en_imp))
      en_importance[[scenario_name]][[fold_name]] <- out$en_imp
  }
  
  saveRDS(lodo_results[[scenario_name]],
          file.path(output_dir, sprintf("04_lodo_results_%s.rds", scenario_name)))
  saveRDS(rf_importance[[scenario_name]],
          file.path(output_dir, sprintf("04_rf_importance_%s.rds", scenario_name)))
  saveRDS(en_importance[[scenario_name]],
          file.path(output_dir, sprintf("04_en_importance_%s.rds", scenario_name)))
}


# -----------------------------------------------------------------------------
# S4.5 — AUROC SUMMARY TABLE (all scenarios combined)
# -----------------------------------------------------------------------------

cat("\n=== S4.5: AUROC summary (all scenarios) ===\n")

auroc_summary_all <- do.call(rbind, lapply(names(lodo_results), function(scenario_name) {
  do.call(rbind, lapply(lodo_results[[scenario_name]], function(r) {
    data.frame(
      scenario    = scenario_name,
      fold        = r$disease_tested,
      n_train     = r$n_train,
      n_test      = r$n_test,
      rf_auroc    = round(r$rf_auroc,   3),
      rf_ci_low   = round(r$rf_ci_low,  3),
      rf_ci_high  = round(r$rf_ci_high, 3),
      svm_auroc   = round(r$svm_auroc,   3),
      svm_ci_low  = round(r$svm_ci_low,  3),
      svm_ci_high = round(r$svm_ci_high, 3),
      en_auroc    = round(r$en_auroc,   3),
      en_ci_low   = round(r$en_ci_low,  3),
      en_ci_high  = round(r$en_ci_high, 3)
    )
  }))
}))

cat("\nAUROC per scenario x LODO fold:\n")
print(auroc_summary_all)

write.csv(auroc_summary_all,
          file.path(output_dir, "04_auroc_summary_all_scenarios.csv"),
          row.names = FALSE)

# -----------------------------------------------------------------------------
# S4.5b — CONFUSION MATRIX SUMMARY (all scenarios)
# -----------------------------------------------------------------------------

confusion_summary_all <- do.call(rbind, lapply(names(lodo_results), function(scenario_name) {
  do.call(rbind, lapply(lodo_results[[scenario_name]], function(r) {
    
    extract_metrics <- function(cm, model) {
      if (is.null(cm)) return(NULL)
      data.frame(
        scenario = scenario_name,
        fold     = r$disease_tested,
        model    = model,
        TP = cm["Case","Case"], FN = cm["Control","Case"],
        FP = cm["Case","Control"], TN = cm["Control","Control"]
      )
    }
    
    rbind(
      extract_metrics(r$rf_confusion,  "Random Forest"),
      extract_metrics(r$svm_confusion, "SVM-RBF"),
      extract_metrics(r$en_confusion,  "Elastic Net")
    )
  }))
}))

write.csv(confusion_summary_all,
          file.path(output_dir, "04_confusion_matrix_summary_all_scenarios.csv"),
          row.names = FALSE)

print(confusion_summary_all)

# -----------------------------------------------------------------------------
# S4.6 — AUROC VISUALISATION: COMPARISON OF THE 3 SCENARIOS
# -----------------------------------------------------------------------------

cat("\n=== S4.6: AUROC visualisation (scenario comparison) ===\n")

scenario_labels <- c(
  no_covar    = "No covariates",
  covar       = "+ Covariates",
  covar_batch = "+ Covariates + Batch"
)

disease_colors <- c(
  "CRC"  = "#E84855",
  "T2D"  = "#3A86FF",
  "ACVD" = "#FF9F1C"
)

auroc_long <- auroc_summary_all |>
  tidyr::pivot_longer(
    cols      = c(rf_auroc, svm_auroc, en_auroc),
    names_to  = "model",
    values_to = "auroc"
  ) |>
  dplyr::mutate(
    ci_low  = dplyr::case_when(
      model == "rf_auroc"  ~ rf_ci_low,
      model == "svm_auroc" ~ svm_ci_low,
      model == "en_auroc"  ~ en_ci_low
    ),
    ci_high = dplyr::case_when(
      model == "rf_auroc"  ~ rf_ci_high,
      model == "svm_auroc" ~ svm_ci_high,
      model == "en_auroc"  ~ en_ci_high
    ),
    model    = dplyr::case_match(model,
                                 "rf_auroc"  ~ "Random Forest",
                                 "svm_auroc" ~ "SVM (RBF)",
                                 "en_auroc"  ~ "Elastic Net"),
    scenario_label = factor(scenario_labels[scenario],
                            levels = scenario_labels)
  )

p_auroc_scenarios <- ggplot(auroc_long,
                            aes(x = fold, y = auroc,
                                color = fold, shape = model,
                                ymin  = ci_low, ymax = ci_high)) +
  geom_pointrange(position = position_dodge(width = 0.5),
                  size = 0.8, linewidth = 0.7) +
  geom_hline(yintercept = 0.5, linetype = "dashed",
             color = "grey50", linewidth = 0.6) +
  facet_wrap(~ scenario_label, nrow = 1) +
  scale_color_manual(values = disease_colors, name = "Test disease") +
  scale_shape_manual(values = c("Random Forest" = 16,
                                "SVM (RBF)"     = 15,
                                "Elastic Net"   = 17),
                     name = "Model") +
  scale_y_continuous(limits = c(0.3, 1.0),
                     breaks = seq(0.3, 1.0, 0.1)) +
  labs(
    title    = "LODO cross-disease AUROC across preprocessing scenarios",
    subtitle = "Point = AUROC | Range = 95% bootstrap CI (n=1000) | Dashed = random classifier",
    x        = "Held-out disease (test set)",
    y        = "AUROC"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        strip.text      = element_text(face = "bold"))

print(p_auroc_scenarios)
ggsave(file.path(figures_dir, "S4.6_auroc_lodo_scenarios.png"),
       p_auroc_scenarios, width = 13, height = 5.5, dpi = 300)

cat("[S4.6] AUROC scenario comparison figure saved.\n\n")


# -----------------------------------------------------------------------------
# S4.7 — FEATURE IMPORTANCE CONSISTENCY ACROSS FOLDS (per scenario, RF vs EN)
# -----------------------------------------------------------------------------
#
# TOP_N = 30 is the PRIMARY threshold used for all downstream analyses
# (Script 5: DeLong, RF/EN direction, Cliff's delta, HUMAnN).
# Do not change this value here to "find more biomarkers" —
# see S4.7c below for the sensitivity analysis of this choice.

cat("=== S4.7: Feature importance consistency across folds (per scenario) ===\n")
cat("(SVM excluded — no native coefficients with an RBF kernel.)\n\n")

TOP_N <- 30

consistency_by_scenario   <- list()
shared_biomarkers_summary <- list()

for (scenario_name in names(SCENARIOS)) {
  
  cat(sprintf("--- Scenario: %s ---\n", scenario_name))
  
  rf_imp_list <- rf_importance[[scenario_name]]
  en_imp_list <- en_importance[[scenario_name]]
  
  # ---- RF consistency --------------------------------------------------------
  rf_consistency <- NULL
  if (length(rf_imp_list) > 0) {
    
    rf_imp_all <- dplyr::bind_rows(rf_imp_list)
    
    rf_top_per_fold <- rf_imp_all |>
      dplyr::group_by(fold) |>
      dplyr::slice_max(importance, n = TOP_N) |>
      dplyr::mutate(rank = dplyr::row_number()) |>
      dplyr::ungroup()
    
    rf_consistency <- rf_top_per_fold |>
      dplyr::group_by(feature) |>
      dplyr::summarise(
        n_folds_top     = dplyr::n_distinct(fold),
        mean_rank       = mean(rank),
        mean_importance = mean(importance),
        .groups         = "drop"
      ) |>
      dplyr::arrange(dplyr::desc(n_folds_top), mean_rank) |>
      dplyr::mutate(consistent = n_folds_top == 3)
    
    cat(sprintf("  [RF] Features in the top-%d across ALL 3 folds: %d\n",
                TOP_N, sum(rf_consistency$consistent)))
    
    write.csv(rf_consistency,
              file.path(output_dir, sprintf("04_rf_feature_consistency_%s.csv", scenario_name)),
              row.names = FALSE)
  }
  
  # ---- EN consistency ---------------------------------------------------------
  en_consistency <- NULL
  if (length(en_imp_list) > 0) {
    
    en_imp_all <- dplyr::bind_rows(en_imp_list)
    
    en_top_per_fold <- en_imp_all |>
      dplyr::group_by(fold) |>
      dplyr::slice_max(abs(importance), n = TOP_N) |>
      dplyr::mutate(rank = dplyr::row_number()) |>
      dplyr::ungroup()
    
    en_consistency <- en_top_per_fold |>
      dplyr::group_by(feature) |>
      dplyr::summarise(
        n_folds_top     = dplyr::n_distinct(fold),
        mean_rank       = mean(rank),
        mean_importance = mean(importance),
        .groups         = "drop"
      ) |>
      dplyr::arrange(dplyr::desc(n_folds_top), mean_rank) |>
      dplyr::mutate(consistent = n_folds_top == 3)
    
    cat(sprintf("  [EN] Features in the top-%d across ALL 3 folds: %d\n",
                TOP_N, sum(en_consistency$consistent)))
    
    write.csv(en_consistency,
              file.path(output_dir, sprintf("04_en_feature_consistency_%s.csv", scenario_name)),
              row.names = FALSE)
  }
  
  # ---- Cross-model overlap ------------------------------------------------
  if (!is.null(rf_consistency) && !is.null(en_consistency)) {
    
    rf_consistent_feat <- rf_consistency |> dplyr::filter(consistent) |> dplyr::pull(feature)
    en_consistent_feat <- en_consistency |> dplyr::filter(consistent) |> dplyr::pull(feature)
    shared_consistent   <- intersect(rf_consistent_feat, en_consistent_feat)
    
    cat(sprintf("  Features consistent across all folds in BOTH RF and EN: %d\n",
                length(shared_consistent)))
    
    if (length(shared_consistent) > 0) {
      print(shared_consistent)
      
      consistency_df <- data.frame(
        scenario           = scenario_name,
        feature            = shared_consistent,
        rf_mean_rank       = rf_consistency$mean_rank[match(shared_consistent, rf_consistency$feature)],
        en_mean_rank       = en_consistency$mean_rank[match(shared_consistent, en_consistency$feature)],
        rf_mean_importance = rf_consistency$mean_importance[match(shared_consistent, rf_consistency$feature)],
        en_mean_importance = en_consistency$mean_importance[match(shared_consistent, en_consistency$feature)]
      )
      
      write.csv(consistency_df,
                file.path(output_dir, sprintf("04_shared_biomarker_candidates_%s.csv", scenario_name)),
                row.names = FALSE)
      
      shared_biomarkers_summary[[scenario_name]] <- consistency_df
    }
  }
  
  consistency_by_scenario[[scenario_name]] <- list(rf = rf_consistency, en = en_consistency)
  
  cat("\n")
}

# ---- NEW: comparison of shared biomarkers across the 3 scenarios
cat("=== S4.7b: Stability of candidate biomarkers across scenarios ===\n")

if (length(shared_biomarkers_summary) > 0) {
  
  all_shared <- dplyr::bind_rows(shared_biomarkers_summary)
  
  biomarker_stability <- all_shared |>
    dplyr::group_by(feature) |>
    dplyr::summarise(
      n_scenarios   = dplyr::n_distinct(scenario),
      scenarios     = paste(scenario, collapse = ", "),
      .groups       = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(n_scenarios))
  
  cat("Shared RF+EN biomarkers, by number of scenarios in which they appear:\n")
  print(biomarker_stability)
  
  write.csv(biomarker_stability,
            file.path(output_dir, "04_biomarker_stability_across_scenarios.csv"),
            row.names = FALSE)
  
  cat(sprintf("\n>> Biomarkers present in all 3 scenarios (robust to covariates/batch): %d\n",
              sum(biomarker_stability$n_scenarios == length(SCENARIOS))))
} else {
  cat("No shared biomarkers found in any scenario.\n")
}


# -----------------------------------------------------------------------------
# NEW — S4.7c: TOP-N THRESHOLD SENSITIVITY ANALYSIS
# -----------------------------------------------------------------------------
#
# Motivation: TOP_N = 30 (above) is the PRIMARY threshold, fixed a priori,
# used for all downstream analyses. Rather than changing it a posteriori
# because it gives "too few" biomarkers (data dredging), several N values
# are tested and compared:
#   (i)  the number of shared RF∩EN biomarkers ACTUALLY observed
#   (ii) the number EXPECTED BY CHANCE if RF and EN ranked features
#        completely independently: approximately N^2 / n_taxa_total
#        (simplified hypergeometric expectation — two independent draws
#        of size N from a pool of n_taxa_total)
#
# Interpretation: if the observed number remains consistently ABOVE the
# number expected by chance across a broad range of N, this supports the
# robustness of the result (RF/EN convergence is unlikely to be due to
# chance). This block does NOT modify TOP_N or the files
# 04_shared_biomarker_candidates_*.csv used by Script 5 — it is a
# complementary robustness check to report in the discussion / appendix.

cat("=== S4.7c: Top-N threshold sensitivity analysis ===\n")

TOP_N_VALUES <- c(10, 20, 30, 50, 75, 100, 150, 200)

n_taxa_total <- ncol(X)  # total number of taxa retained after Script 2/3
cat(sprintf("Total number of taxa in the pool (n_taxa_total): %d\n", n_taxa_total))
cat(sprintf("N values tested: %s\n\n", paste(TOP_N_VALUES, collapse = ", ")))

# Reusable function: reproduces the S4.7 logic for a given N,
# and returns only the number + list of shared RF∩EN biomarkers
# consistent across the 3 folds (WITHOUT retraining any model — this block
# uses the rf_importance / en_importance tables already calculated in S4.4b,
# so it is fast to run).

count_shared_biomarkers_at_n <- function(rf_imp_list, en_imp_list, top_n) {
  
  if (length(rf_imp_list) == 0 || length(en_imp_list) == 0) {
    return(list(n_shared = NA_integer_, features = character(0)))
  }
  
  rf_imp_all <- dplyr::bind_rows(rf_imp_list)
  en_imp_all <- dplyr::bind_rows(en_imp_list)
  
  rf_consistent_feat <- rf_imp_all |>
    dplyr::group_by(fold) |>
    dplyr::slice_max(importance, n = top_n) |>
    dplyr::ungroup() |>
    dplyr::group_by(feature) |>
    dplyr::summarise(n_folds_top = dplyr::n_distinct(fold), .groups = "drop") |>
    dplyr::filter(n_folds_top == 3) |>
    dplyr::pull(feature)
  
  en_consistent_feat <- en_imp_all |>
    dplyr::group_by(fold) |>
    dplyr::slice_max(abs(importance), n = top_n) |>
    dplyr::ungroup() |>
    dplyr::group_by(feature) |>
    dplyr::summarise(n_folds_top = dplyr::n_distinct(fold), .groups = "drop") |>
    dplyr::filter(n_folds_top == 3) |>
    dplyr::pull(feature)
  
  shared <- intersect(rf_consistent_feat, en_consistent_feat)
  
  list(n_shared = length(shared), features = shared)
}

sensitivity_rows <- list()

for (scenario_name in names(SCENARIOS)) {
  
  cat(sprintf("--- Scenario: %s ---\n", scenario_name))
  
  rf_imp_list <- rf_importance[[scenario_name]]
  en_imp_list <- en_importance[[scenario_name]]
  
  for (n in TOP_N_VALUES) {
    
    res <- count_shared_biomarkers_at_n(rf_imp_list, en_imp_list, n)
    expected_by_chance <- (n^2) / n_taxa_total
    
    cat(sprintf("  N=%-4d: observed = %-3s | expected by chance ~= %.2f | features: %s\n",
                n,
                ifelse(is.na(res$n_shared), "NA", res$n_shared),
                expected_by_chance,
                ifelse(length(res$features) > 0, paste(res$features, collapse = "; "), "-")))
    
    sensitivity_rows[[paste(scenario_name, n, sep = "_")]] <- data.frame(
      scenario            = scenario_name,
      top_n               = n,
      n_shared_observed   = res$n_shared,
      n_shared_expected   = expected_by_chance,
      features            = ifelse(length(res$features) > 0,
                                   paste(res$features, collapse = "; "),
                                   NA_character_)
    )
  }
  cat("\n")
}

sensitivity_df <- dplyr::bind_rows(sensitivity_rows)

write.csv(sensitivity_df,
          file.path(output_dir, "04_topn_sensitivity_analysis.csv"),
          row.names = FALSE)

cat("[S4.7c] Saved 04_topn_sensitivity_analysis.csv\n\n")

# ---- Visualisation: observed vs. expected by chance, by scenario ----------

p_sensitivity <- ggplot(sensitivity_df, aes(x = top_n)) +
  geom_line(aes(y = n_shared_expected, linetype = "Expected by chance (N²/n_taxa)"),
            color = "grey40", linewidth = 0.7) +
  geom_point(aes(y = n_shared_observed, color = scenario),
             size = 2.5) +
  geom_line(aes(y = n_shared_observed, color = scenario),
            linewidth = 0.7) +
  scale_color_manual(values = c(no_covar = "#2E86AB", covar = "#57CC99", covar_batch = "#E84855"),
                     name = "Scenario",
                     labels = scenario_labels) +
  scale_linetype_manual(values = c("Expected by chance (N²/n_taxa)" = "dashed"), name = NULL) +
  labs(
    title    = "Sensitivity of shared RF∩EN biomarker count to top-N threshold",
    subtitle = sprintf("Observed vs. expected-by-chance overlap | n_taxa_total = %d | current thesis threshold: N = 30",
                       n_taxa_total),
    x        = "Top-N threshold used to define 'consistent' features",
    y        = "Number of shared RF∩EN biomarkers (consistent across all 3 folds)"
  ) +
  geom_vline(xintercept = 30, linetype = "dotted", color = "black", linewidth = 0.5) +
  annotate("text", x = 30, y = max(sensitivity_df$n_shared_expected, na.rm = TRUE),
           label = "N = 30 (main analysis)", angle = 90, vjust = -0.5, hjust = 1,
           size = 3, color = "black") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(p_sensitivity)
ggsave(file.path(figures_dir, "S4.7c_topn_sensitivity.png"),
       p_sensitivity, width = 9, height = 6, dpi = 300)

cat("[S4.7c] Saved figures/ML/S4.7c_topn_sensitivity.png\n\n")

cat("NOTE: this block is a robustness check. The main threshold used\n")
cat("for Script 5 and the rest of the thesis remains TOP_N = 30 (see S4.7 above).\n")
cat("Consult 04_topn_sensitivity_analysis.csv to see whether new candidates\n")
cat("appear at higher N values, and compare them with the chance expectation\n")
cat("before considering them reliable biomarkers.\n\n")


# -----------------------------------------------------------------------------
# S4.8 — FEATURE IMPORTANCE HEATMAP (RF, covar_batch scenario — most complete)
# -----------------------------------------------------------------------------

cat("\n=== S4.8: Feature importance heatmap (covar_batch scenario) ===\n")

rf_consistency_final <- consistency_by_scenario[["covar_batch"]]$rf
rf_imp_all_final     <- dplyr::bind_rows(rf_importance[["covar_batch"]])

if (!is.null(rf_consistency_final) && nrow(rf_imp_all_final) > 0) {
  
  top_rf_features <- rf_consistency_final |>
    dplyr::slice_max(n_folds_top, n = 20, with_ties = FALSE) |>
    dplyr::pull(feature)
  
  rf_heatmap_df <- rf_imp_all_final |>
    dplyr::filter(feature %in% top_rf_features) |>
    dplyr::mutate(
      feature_short = stringr::str_extract(feature, "[^.]+\\.[^.]+$"),
      feature_short = stringr::str_replace(feature_short, "^s\\.", ""),
      fold_label    = paste0("Test: ", disease_tested)
    )
  
  p_rf_heatmap <- ggplot(rf_heatmap_df,
                         aes(x = fold_label,
                             y = reorder(feature_short, importance),
                             fill = importance)) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_gradient2(low = "white", high = "#E84855",
                         name = "Permutation\nimportance") +
    labs(
      title    = "RF permutation importance - top 20 consistent features",
      subtitle = "Scenario: covariates + batch correction | Ranked by consistency across all 3 LODO folds",
      x        = "LODO fold",
      y        = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_text(size = 9), legend.position = "right")
  
  print(p_rf_heatmap)
  ggsave(file.path(figures_dir, "S4.8_rf_importance_heatmap_covar_batch.png"),
         p_rf_heatmap, width = 9, height = 7, dpi = 300)
  
  cat("[S4.8] Feature importance heatmap saved.\n\n")
} else {
  cat("[S4.8] Not enough data for the heatmap (covar_batch scenario).\n\n")
}


# -----------------------------------------------------------------------------
# S4.9 — SUMMARY
# -----------------------------------------------------------------------------

cat("=== S4.9: Saving outputs ===\n")

cat("\nFiles saved to", output_dir, ":\n")
cat("  04_lodo_results_[scenario].rds               — full LODO results per scenario\n")
cat("  04_rf_importance_[scenario].rds              — RF permutation importances per scenario\n")
cat("  04_en_importance_[scenario].rds              — EN feature weights per scenario\n")
cat("  04_auroc_summary_all_scenarios.csv           — AUROC table, all scenarios x folds x models\n")
cat("  04_confusion_matrix_summary_all_scenarios.csv — Confusion matrices, all scenarios\n")
cat("  04_rf_feature_consistency_[scenario].csv      — RF consistency per scenario\n")
cat("  04_en_feature_consistency_[scenario].csv      — EN consistency per scenario\n")
cat("  04_shared_biomarker_candidates_[scenario].csv — RF+EN shared biomarkers per scenario\n")
cat("  04_biomarker_stability_across_scenarios.csv   — biomarkers robust to covariates/batch\n")
cat("  04_topn_sensitivity_analysis.csv               — top-N sensitivity analysis (NEW)\n")
cat("\nModels saved to", models_dir, ":\n")
cat("  04_[rf|svm|siamcat]_[scenario]_[fold].rds\n")
cat("\nFigures saved to", figures_dir, ":\n")
cat("  S4.6_auroc_lodo_scenarios.png                 — AUROC, 3 scenarios side by side\n")
cat("  S4.7c_topn_sensitivity.png                    — top-N sensitivity vs. chance (NEW)\n")
cat("  S4.8_rf_importance_heatmap_covar_batch.png    — RF heatmap (covar_batch scenario)\n")

cat("\n=== Script 4 complete. ===\n\n")
cat("PIPELINE STATUS:\n")
cat("  Script 1: Data acquisition & merging                         [DONE]\n")
cat("  Script 2: QC, CLR, batch effect assessment                   [DONE]\n")
cat("  Script 3: ML preparation (LODO cross-disease)                [DONE]\n")
cat("  Script 4: RF (ranger) + SVM-RBF (e1071) + EN (SIAMCAT)       [DONE]\n")
cat("             x 3 scenarios (no_covar / covar / covar_batch)    [DONE]\n")
cat("             + top-N sensitivity analysis (S4.7c)              [DONE]\n")
cat("  Script 5: Results, biomarker interpretation                  [NEXT]\n")
cat("\n===")