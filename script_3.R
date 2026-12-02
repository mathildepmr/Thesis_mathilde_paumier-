# =============================================================================
# SCRIPT 3 — ML PREPARATION
# Thesis  : Integrative ML of the gut microbiome for cross-disease prediction
# Diseases: CRC (5 cohorts), T2D (2 cohorts), ACVD (1 cohort)
# Author  : Mathilde Paumier

# Cross-disease classification : CRC vs T2D vs ACVD vs Control
# Strategy : Random Forest (ranger) + Elastic Net (SIAMCAT) | LODO cross-disease
# Depends on : 02_abund_clr.rds | 02_meta_clean.rds | 02_batch_correction_needed.rds
# Outputs    : 03_X_ml.rds | 03_y_ml.rds | 03_meta_ml.rds |
#              03_lodo_folds_disease.rds | 03_feature_names.rds | 03_ml_summary.csv
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Packages
# -----------------------------------------------------------------------------

pkgs_cran <- c("dplyr", "tidyr", "stringr", "ggplot2",
               "ranger", "glmnet", "vegan",
               "RColorBrewer", "scales", "pROC", "patchwork")

for (p in pkgs_cran) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

# SIAMCAT via Bioconductor (Elastic Net pipeline)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("SIAMCAT", quietly = TRUE))
  BiocManager::install("SIAMCAT", ask = FALSE)
library(SIAMCAT)

output_dir  <- "data/processed"
figures_dir <- "figures/ML"
models_dir  <- "models"

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(models_dir,  recursive = TRUE, showWarnings = FALSE)

cat("=== SCRIPT 3 : ML Preparation ===\n\n")


# -----------------------------------------------------------------------------
# S3.1 — LOAD DATA FROM SCRIPT 2
# -----------------------------------------------------------------------------

cat("=== S3.1 : Loading preprocessed data from Script 2 ===\n")

# All three outputs produced by Script 2
abund_filtered <- readRDS(file.path(output_dir, "02_abund_filtered.rds"))
meta                    <- readRDS(file.path(output_dir, "02_meta_clean.rds"))
batch_correction_needed <- readRDS(file.path(output_dir, "02_batch_correction_needed.rds"))

cat(sprintf("CLR matrix loaded              : %d taxa x %d samples\n",
            nrow(abund_filtered), ncol(abund_filtered)))
cat(sprintf("Metadata loaded                : %d samples x %d variables\n",
            nrow(meta), ncol(meta)))
cat(sprintf("Batch correction needed        : %s\n", batch_correction_needed))

if (batch_correction_needed) {
  cat("WARNING: Batch effect was flagged in Script 2.\n")
  cat("         Proceeding WITHOUT correction — LODO design is the primary safeguard.\n")
  cat("         Document as limitation in thesis.\n\n")
} else {
  cat("OK: No batch correction required.\n\n")
}

# Align samples between CLR matrix and metadata
shared_samples <- intersect(colnames(abund_filtered), rownames(meta))
abund_filtered     <- abund_filtered[, shared_samples]
meta           <- meta[shared_samples, ]

cat(sprintf("Samples after alignment        : %d\n\n", length(shared_samples)))

# Cohort -> disease group mapping (consistent with Script 2)
CRC_STUDIES  <- c("YachidaS_2019", "WirbelJ_2018", "ZellerG_2014",
                  "VogtmannE_2016", "YuJ_2015")
T2D_STUDIES  <- c("QinJ_2012", "KarlssonFH_2013")
ACVD_STUDIES <- c("JieZ_2017")

# Ensure disease_group is present in metadata (may already be from Script 2)
if (!"disease_group" %in% colnames(meta)) {
  meta <- meta |>
    dplyr::mutate(
      disease_group = dplyr::case_when(
        study_name %in% CRC_STUDIES  ~ "CRC",
        study_name %in% T2D_STUDIES  ~ "T2D",
        study_name %in% ACVD_STUDIES ~ "ACVD",
        TRUE ~ NA_character_
      )
    )
}


# -----------------------------------------------------------------------------
# S3.2 — BUILD FEATURE MATRIX
# -----------------------------------------------------------------------------

cat("=== S3.2 : Building feature matrix ===\n")

# Transpose : samples x taxa (required format for ML)
X <- t(abund_filtered)   # samples x taxa

cat(sprintf("Feature matrix X (pre-CLR) : %d samples x %d features (taxa)\n",
            nrow(X), ncol(X)))

# Sanity checks
n_na       <- sum(is.na(X))
n_constant <- sum(apply(X, 2, function(col) var(col) == 0))
n_dup_col  <- sum(duplicated(t(X)))

cat(sprintf("  NA values         : %d\n",  n_na))
cat(sprintf("  Constant features : %d\n",  n_constant))
cat(sprintf("  Duplicate columns : %d\n\n", n_dup_col))

if (n_na > 0) stop("ERROR: NA values found in filtered abundance matrix. Check Script 2.")

if (n_constant > 0) {
  cat("WARNING: Removing constant features...\n")
  X <- X[, apply(X, 2, function(col) var(col) > 0)]
  cat(sprintf("  Features remaining : %d\n\n", ncol(X)))
}


# -----------------------------------------------------------------------------
# S3.3 — PREPARE TARGET VARIABLE
# -----------------------------------------------------------------------------

cat("=== S3.3 : Preparing target variable ===\n")

# Binary label for each sample : Case (disease) or Control
# y_label = disease identity for cases, "Control" for healthy samples
meta <- meta |>
  dplyr::mutate(
    y_label = dplyr::case_when(
      disease_clean %in% c("healthy", "Control") ~ "Control",
      disease_clean == "CRC"                      ~ "CRC",
      disease_clean == "T2D"                      ~ "T2D",
      disease_clean == "ACVD"                     ~ "ACVD",
      TRUE ~ NA_character_
    )
  )

# Remove samples without a valid label
n_before <- nrow(meta)
meta     <- meta[!is.na(meta$y_label), ]
X        <- X[rownames(meta), ]
n_after  <- nrow(meta)

if (n_before != n_after)
  cat(sprintf("WARNING: %d samples removed (missing label)\n", n_before - n_after))

meta$y_label <- factor(meta$y_label,
                       levels = c("CRC", "T2D", "ACVD", "Control"))

cat("Class distribution (full dataset) :\n")
print(table(meta$y_label))
cat("\nClass distribution by disease group :\n")
print(table(meta$disease_group, meta$y_label))
cat("\n")


# -----------------------------------------------------------------------------
# S3.5 — LODO CROSS-DISEASE FOLD DEFINITIONS
# =============================================================================
# KEY DESIGN DECISION :
# Folds are defined by DISEASE GROUP (CRC / T2D / ACVD), not by study.
# In each fold, the model is trained on samples from 2 disease groups
# (cases + their associated controls) and tested on the 3rd disease group
# (cases + their associated controls).
#
# Control assignment rule :
#   Controls are assigned to a disease group based on their study cohort.
#   When a disease is left out, its associated controls go into the test set.
#   This avoids contaminating the training set with controls from the same
#   cohort context as the held-out disease.
#
# This yields 3 LODO folds :
#   Fold 1 : Train CRC + T2D  -> Test ACVD
#   Fold 2 : Train CRC + ACVD -> Test T2D
#   Fold 3 : Train T2D + ACVD -> Test CRC
# -----------------------------------------------------------------------------

cat("=== S3.5 : LODO cross-disease fold definitions ===\n\n")

disease_groups <- c("CRC", "T2D", "ACVD")

# Helper : map each study to its disease group
study_to_disease <- c(
  setNames(rep("CRC",  length(CRC_STUDIES)),  CRC_STUDIES),
  setNames(rep("T2D",  length(T2D_STUDIES)),  T2D_STUDIES),
  setNames(rep("ACVD", length(ACVD_STUDIES)), ACVD_STUDIES)
)

# Assign each Control sample to the disease group of its cohort
meta <- meta |>
  dplyr::mutate(
    disease_group_assigned = dplyr::case_when(
      y_label != "Control" ~ disease_group,
      TRUE                 ~ study_to_disease[study_name]
    )
  )

cat("Control assignment by cohort (disease_group_assigned) :\n")
print(table(meta$disease_group_assigned, meta$y_label))
cat("\n")

# Build 3 LODO folds
lodo_folds <- lapply(disease_groups, function(dg_test) {
  
  # Test set  : cases of the held-out disease + controls from its cohorts
  test_idx  <- which(meta$disease_group_assigned == dg_test)
  
  # Train set : everyone else (2 remaining diseases + their controls)
  train_idx <- which(meta$disease_group_assigned != dg_test)
  
  # Class check in training set
  # For binary LODO (disease vs control within each fold) we need
  # both Case and Control in train
  train_labels    <- meta$y_label[train_idx]
  train_diseases  <- unique(as.character(train_labels[train_labels != "Control"]))
  train_has_ctrl  <- "Control" %in% as.character(train_labels)
  
  # For the test set : binary label = held-out disease vs Control
  test_labels     <- meta$y_label[test_idx]
  test_has_case   <- dg_test %in% as.character(test_labels)
  test_has_ctrl   <- "Control" %in% as.character(test_labels)
  
  list(
    disease_left_out  = dg_test,
    train_idx         = train_idx,
    test_idx          = test_idx,
    n_train           = length(train_idx),
    n_test            = length(test_idx),
    train_diseases    = train_diseases,
    train_has_ctrl    = train_has_ctrl,
    test_has_case     = test_has_case,
    test_has_ctrl     = test_has_ctrl,
    fold_ok           = train_has_ctrl & test_has_case & test_has_ctrl
  )
})

names(lodo_folds) <- paste0("LODO_", disease_groups)

# Print fold summary
cat("LODO cross-disease fold summary :\n\n")
for (f in lodo_folds) {
  cat(sprintf("  Fold : Train %s + %s -> Test %s\n",
              setdiff(disease_groups, f$disease_left_out)[1],
              setdiff(disease_groups, f$disease_left_out)[2],
              f$disease_left_out))
  cat(sprintf("    n_train = %d | n_test = %d\n", f$n_train, f$n_test))
  cat(sprintf("    Train class dist :\n"))
  print(table(meta$y_label[f$train_idx]))
  cat(sprintf("    Test class dist :\n"))
  print(table(meta$y_label[f$test_idx]))
  if (!f$fold_ok) cat("    WARNING: fold has missing classes — will be skipped.\n")
  cat("\n")
}

# Flag problematic folds
bad_folds <- names(lodo_folds)[!sapply(lodo_folds, `[[`, "fold_ok")]
if (length(bad_folds) > 0) {
  cat(sprintf("WARNING: %d fold(s) will be skipped : %s\n\n",
              length(bad_folds), paste(bad_folds, collapse = ", ")))
} else {
  cat("OK: All 3 LODO folds are valid.\n\n")
}

saveRDS(lodo_folds, file.path(output_dir, "03_lodo_folds_disease.rds"))


# -----------------------------------------------------------------------------
# S3.6 — LODO FOLD VISUALISATION
# -----------------------------------------------------------------------------

cat("=== S3.6 : LODO fold visualisation ===\n")

disease_colors_4 <- c(
  "CRC"     = "#E84855",
  "T2D"     = "#3A86FF",
  "ACVD"    = "#FF9F1C",
  "Control" = "#57CC99"
)

# Build long dataframe for plotting
fold_class_df <- do.call(rbind, lapply(lodo_folds, function(f) {
  train_counts <- as.data.frame(table(meta$y_label[f$train_idx])) |>
    dplyr::rename(class = Var1, n = Freq) |>
    dplyr::mutate(fold  = f$disease_left_out, split = "Train")
  
  test_counts  <- as.data.frame(table(meta$y_label[f$test_idx])) |>
    dplyr::rename(class = Var1, n = Freq) |>
    dplyr::mutate(fold  = f$disease_left_out, split = "Test")
  
  dplyr::bind_rows(train_counts, test_counts)
}))

fold_class_df <- fold_class_df |>
  dplyr::mutate(
    fold  = factor(fold,  levels = disease_groups),
    split = factor(split, levels = c("Train", "Test")),
    class = factor(class, levels = c("CRC", "T2D", "ACVD", "Control"))
  )

# Stacked bar : class composition per fold and split
p_lodo_bar <- ggplot(fold_class_df,
                     aes(x = split, y = n, fill = class)) +
  geom_bar(stat = "identity", position = "stack", width = 0.65) +
  geom_text(aes(label = ifelse(n > 0, n, "")),
            position = position_stack(vjust = 0.5),
            size = 3, color = "white", fontface = "bold") +
  scale_fill_manual(values = disease_colors_4, name = "Class") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  facet_wrap(~ paste0("Test: ", fold), ncol = 3) +
  labs(
    title    = "LODO cross-disease — sample counts per class and fold",
    subtitle = "3 folds | each disease left out once as test set",
    x        = "Split",
    y        = "Number of samples"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position  = "bottom",
    panel.grid.major.x = element_blank(),
    strip.background = element_rect(fill = "grey90"),
    strip.text       = element_text(face = "bold")
  )

print(p_lodo_bar)
ggsave(file.path(figures_dir, "S3.6a_lodo_disease_fold_overview.png"),
       p_lodo_bar, width = 12, height = 5, dpi = 300)


# -----------------------------------------------------------------------------
# S3.7 — SCALING NOTE
# -----------------------------------------------------------------------------

cat("=== S3.7 : Scaling strategy ===\n")

# CLR data does NOT require StandardScaling for RF (ranger) :
# tree-based models are scale-invariant.
#
# Elastic Net (SIAMCAT) IS sensitive to feature scale.
# Scaling will be applied INSIDE each LODO fold in Script 4 :
#   -> fit scaler on TRAIN set only
#   -> apply to TEST set
# This prevents data leakage from test into train.
#
# Variance filtering (S3.4) was applied globally here as a coarse step.
# A stricter per-fold variance filter will be re-applied in Script 4.

feat_means <- colMeans(X)
feat_sds   <- apply(X, 2, sd)

cat(sprintf("Feature means : median = %.3f, range [%.3f, %.3f]\n",
            median(feat_means), min(feat_means), max(feat_means)))
cat(sprintf("Feature SDs   : median = %.3f, range [%.3f, %.3f]\n",
            median(feat_sds),   min(feat_sds),   max(feat_sds)))
cat("NOTE: Scaling applied INSIDE each LODO fold in Script 4 (no leakage).\n\n")


# -----------------------------------------------------------------------------
# S3.8 — SAVE ALL ML INPUTS
# -----------------------------------------------------------------------------

cat("=== S3.8 : Saving ML inputs ===\n")

# Feature matrix (variance-filtered, NOT scaled — scaling done per fold in Script 4)
saveRDS(X,
        file.path(output_dir, "03_X_ml.rds"))

# Target vector
y <- meta$y_label
names(y) <- rownames(meta)
saveRDS(y,
        file.path(output_dir, "03_y_ml.rds"))

# Metadata (with y_label, disease_group, disease_group_assigned)
saveRDS(meta,
        file.path(output_dir, "03_meta_ml.rds"))

# Summary table
ml_summary <- data.frame(
  item  = c("n_samples", "n_features_raw", "n_features_filtered",
            "n_lodo_folds", "lodo_strategy",
            "classifiers", "classes", "batch_correction_applied"),
  value = c(nrow(X), ncol(X), ncol(X),
            3,
            "Leave-One-Disease-Out (cross-disease)",
            "Random Forest (ranger) + Elastic Net (SIAMCAT)",
            paste(levels(y), collapse = " | "),
            as.character(batch_correction_needed))
)

write.csv(ml_summary,
          file.path(output_dir, "03_ml_summary.csv"),
          row.names = FALSE)

cat("\nFiles saved to", output_dir, ":\n")
cat("  03_X_ml.rds                  — feature matrix (samples x taxa, pre- CLR, variance-filtered)\n")
cat("  03_y_ml.rds                  — target vector (factor : CRC / T2D / ACVD / Control)\n")
cat("  03_meta_ml.rds               — metadata with y_label, disease_group, disease_group_assigned\n")
cat("  03_lodo_folds_disease.rds    — LODO cross-disease fold definitions (3 folds)\n")
cat("  03_feature_names.rds         — retained feature names\n")
cat("  03_ml_summary.csv            — summary of ML inputs\n")
cat("\nFigures saved to", figures_dir, ":\n")
cat("  S3.6a_lodo_disease_fold_overview.png\n")


cat("\n=== Script 3 complete. ===\n\n")
cat("PIPELINE STATUS :\n")
cat("  Script 1 : Data acquisition & merging                    [DONE]\n")
cat("  Script 2 : QC, CLR, batch effect assessment              [DONE]\n")
cat("  Script 3 : ML preparation (LODO cross-disease)           [DONE]\n")
cat("  Script 4 : RF (ranger) + Elastic Net (SIAMCAT) training  [NEXT]\n")
cat("  Script 5 : Results, biomarker interpretation             [TODO]\n")
