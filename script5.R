# =============================================================================
# THESIS — Gut Microbiome NCD Pipeline
# Mathilde Paumier
#
# =============================================================================
# SCRIPT 5 — DOWNSTREAM ANALYSIS (v2 — corrected for Script 4's 3-scenario structure)
# Part A : Post-hoc statistical tests on Script 4 outputs
#          (DeLong AUROC comparison, RF/EN direction agreement,
#           differential abundance robustness check, effect sizes)
# Part B : HUMAnN MetaCyc pathway integration
#          (differential pathway abundance + linking biomarker taxa to
#           the pathways they carry)
#
# CHANGELOG v2 :
#   - FIXED : Script 4 now saves per-scenario outputs
#     (04_lodo_results_[scenario].rds, 04_rf_importance_[scenario].rds,
#     04_en_importance_[scenario].rds, 04_shared_biomarker_candidates_[scenario].csv).
#     v1 of this script tried to load unsuffixed filenames that no longer
#     exist and would fail at S5.1. S5.2 (DeLong) and S5.4 (RF/EN direction)
#     are now run per scenario (no_covar / covar / covar_batch), consistent
#     with the 3-scenario design and with the Methods section describing
#     biomarker stability across scenarios.
#   - FIXED : S5.4 direction-of-effect now uses X_clr_full (CLR-transformed)
#     instead of raw X, consistent with the Methods text ("sign of the mean
#     CLR difference between cases and controls").
#   - S5.5 (Wilcoxon+FDR robustness check) and S5.6 (Cliff's delta) remain
#     scenario-independent : S5.5 is a model-free check on the full CLR
#     matrix, not tied to any scenario; S5.6 is run directly on the final
#     BIOMARKER_SPECIES list (biological candidates retained for
#     interpretation), not on a single scenario's shared_df.
#   - Part B (HUMAnN) unchanged in logic, still keyed on BIOMARKER_SPECIES.
#
# Rationale (as discussed) :
#   - DeLong test needed because you now have 3 correlated ROC curves per
#     fold (RF/SVM/EN) and no test yet says whether RF beats EN/SVM
#     significantly — now computed per scenario as well.
#   - Differential abundance (Wilcoxon + FDR) is the complementary,
#     model-free robustness check flagged earlier for the concern that
#     permutation importance may underdetect low-abundance taxa due to
#     CLR noise on sparse features.
#   - Pathways come from HUMAnN (MetaCyc). Both a differential-abundance
#     analysis on pathways AND a "which pathways does my biomarker
#     species carry" analysis are done, then cross-referenced.
#   - SHAP interpretation dropped : blocked locally by a gfortran/toolchain
#     issue, and not essential for a M2/thèse-level analysis — RF
#     permutation importance + EN SIAMCAT weights (both from Script 4)
#     already carry the biomarker interpretation. SVM was never used for
#     biomarker interpretation anyway (kernel trick precludes native
#     coefficients); its role is performance comparison only, still
#     covered by the DeLong test below.
#
#
# Depends on : 04_lodo_results_[scenario].rds |
#              04_rf_importance_[scenario].rds |
#              04_en_importance_[scenario].rds |
#              04_shared_biomarker_candidates_[scenario].csv |
#              03_X_ml.rds | 03_y_ml.rds | 03_meta_ml.rds |
#              HUMAnN pathabundance table (external)
# Outputs    : 05_delong_tests_[scenario].csv | 05_delong_tests_all_scenarios.csv |
#              05_rf_en_agreement_[scenario].csv |
#              05_differential_abundance_taxa.csv |
#              05_biomarker_effect_sizes.csv |
#              05_pathway_differential_abundance.csv |
#              05_biomarker_pathway_links.csv |
#              05_biomarker_pathways_crossref.csv
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Packages
# -----------------------------------------------------------------------------

pkgs_cran <- c("dplyr", "tidyr", "stringr", "ggplot2", "pROC", "effsize", "readr", "tibble", "scales")

for (p in pkgs_cran) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

# SummarizedExperiment is Bioconductor, not CRAN — needed to read the
# curatedMetagenomicData-style pathway object loaded in S5.7.
if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("SummarizedExperiment", update = FALSE, ask = FALSE)
}
library(SummarizedExperiment)

output_dir  <- "data/processed"
figures_dir <- "figures/downstream"

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== SCRIPT 5 (v2) : Downstream analysis — post-hoc stats + HUMAnN pathways ===\n\n")


# -----------------------------------------------------------------------------
# S5.1 — LOAD SCRIPT 3/4 OUTPUTS (per scenario)
# -----------------------------------------------------------------------------

cat("=== S5.1 : Loading Script 3/4 outputs (per scenario) ===\n")

X    <- readRDS(file.path(output_dir, "03_X_ml.rds"))
y    <- readRDS(file.path(output_dir, "03_y_ml.rds"))
meta <- readRDS(file.path(output_dir, "03_meta_ml.rds"))

disease_groups <- c("CRC", "T2D", "ACVD")
SCENARIOS      <- c("no_covar", "covar", "covar_batch")

lodo_results  <- list()  # lodo_results[[scenario]][[fold]]
rf_importance <- list()  # rf_importance[[scenario]][[fold]]
en_importance <- list()  # en_importance[[scenario]][[fold]]
shared_df_all <- list()  # shared_df_all[[scenario]] : data.frame from 04_shared_biomarker_candidates_[scenario].csv

for (scenario_name in SCENARIOS) {
  
  lodo_path   <- file.path(output_dir, sprintf("04_lodo_results_%s.rds", scenario_name))
  rf_path     <- file.path(output_dir, sprintf("04_rf_importance_%s.rds", scenario_name))
  en_path     <- file.path(output_dir, sprintf("04_en_importance_%s.rds", scenario_name))
  shared_path <- file.path(output_dir, sprintf("04_shared_biomarker_candidates_%s.csv", scenario_name))
  
  if (!file.exists(lodo_path)) {
    cat(sprintf("  WARNING : %s not found — scenario '%s' skipped for LODO-based tests.\n",
                lodo_path, scenario_name))
    next
  }
  
  lodo_results[[scenario_name]]  <- readRDS(lodo_path)
  rf_importance[[scenario_name]] <- if (file.exists(rf_path)) readRDS(rf_path) else list()
  en_importance[[scenario_name]] <- if (file.exists(en_path)) readRDS(en_path) else list()
  
  if (file.exists(shared_path)) {
    shared_df_all[[scenario_name]] <- read.csv(shared_path, stringsAsFactors = FALSE)
  } else {
    cat(sprintf("  NOTE : %s not found — no shared RF∩EN candidates logged for scenario '%s'.\n",
                shared_path, scenario_name))
  }
  
  cat(sprintf("  [%s] Loaded %d LODO fold(s) | %d RF importance set(s) | %d EN importance set(s)\n",
              scenario_name,
              length(lodo_results[[scenario_name]]),
              length(rf_importance[[scenario_name]]),
              length(en_importance[[scenario_name]])))
}
cat("\n")


# Final biological candidates retained for interpretation
BIOMARKER_SPECIES <- c(
  "s__Streptococcus_salivarius",
  "s__Roseburia_intestinalis"
  # , "s__Xxx_yyy"  # add remaining RF-consistent features here once finalised
)


# -----------------------------------------------------------------------------
# S5.1B — HELPER FUNCTIONS (CLR transform) + FULL CLR MATRIX
# -----------------------------------------------------------------------------

clr_transform_all <- function(Xmat) {
  result <- apply(Xmat, 1, function(x) {
    min_nz <- min(x[x > 0], na.rm = TRUE)
    pseudo <- min_nz / 2
    x_ps   <- x + pseudo
    log(x_ps / exp(mean(log(x_ps))))
  })
  t(result)
}

X_clr_full <- clr_transform_all(as.matrix(X))

cat(sprintf("[S5.1B] CLR-transformed full feature matrix ready (%d samples x %d features)\n\n",
            nrow(X_clr_full), ncol(X_clr_full)))


# -----------------------------------------------------------------------------
# HELPER — Map short species names (s__Species) to full taxonomy feature names
# -----------------------------------------------------------------------------

find_species_feature <- function(species, feature_names) {
  hits <- feature_names[grepl(paste0("(^|\\|)", species, "$"), feature_names)]
  
  if (length(hits) == 0) {
    return(NA_character_)
  }
  
  if (length(hits) > 1) {
    warning(sprintf("Multiple matches found for '%s': %s", species, paste(hits, collapse = " ; ")))
  }
  
  hits[1]
}

# Feature mapping diagnostic check
cat("=== Diagnostic: Verifying Biomarker Feature Mapping ===\n")
for (feat in BIOMARKER_SPECIES) {
  mapped <- find_species_feature(feat, colnames(X_clr_full))
  cat(sprintf("  %-35s -> %s\n", feat, ifelse(is.na(mapped), "NOT FOUND", mapped)))
}
cat("\n")


# =============================================================================
# PART A — POST-HOC STATISTICAL TESTS
# =============================================================================

# -----------------------------------------------------------------------------
# S5.2 — DELONG TEST : PAIRWISE AUROC COMPARISON (RF vs EN vs SVM), PER SCENARIO
# -----------------------------------------------------------------------------

cat("=== S5.2 : DeLong pairwise AUROC comparisons (per scenario) ===\n")

delong_results <- list()

for (scenario_name in names(lodo_results)) {
  
  cat(sprintf("--- Scenario : %s ---\n", scenario_name))
  
  for (fold_name in names(lodo_results[[scenario_name]])) {
    
    r <- lodo_results[[scenario_name]][[fold_name]]
    
    pairs <- list(
      c("RF_vs_EN",  "rf_roc",  "en_roc"),
      c("RF_vs_SVM", "rf_roc",  "svm_roc"),
      c("EN_vs_SVM", "en_roc",  "svm_roc")
    )
    
    for (pair in pairs) {
      
      roc_a <- r[[pair[2]]]
      roc_b <- r[[pair[3]]]
      
      if (is.null(roc_a) || is.null(roc_b)) {
        cat(sprintf("  [%s] %s : skipped (missing ROC object)\n", fold_name, pair[1]))
        next
      }
      
      test <- tryCatch(
        pROC::roc.test(roc_a, roc_b, method = "delong"),
        error = function(e) {
          cat(sprintf("  [%s] %s : DeLong test failed (%s)\n", fold_name, pair[1], e$message))
          NULL
        }
      )
      
      if (!is.null(test)) {
        key <- paste(scenario_name, fold_name, pair[1], sep = "_")
        delong_results[[key]] <- data.frame(
          scenario    = scenario_name,
          fold        = fold_name,
          disease     = r$disease_tested,
          comparison  = pair[1],
          auroc_a     = as.numeric(test$estimate[1]),
          auroc_b     = as.numeric(test$estimate[2]),
          delta_auroc = as.numeric(test$estimate[1] - test$estimate[2]),
          z_stat      = as.numeric(test$statistic),
          p_value     = test$p.value
        )
        cat(sprintf("  [%s] %s : ΔAUROC = %.3f | p = %.4f\n",
                    fold_name, pair[1],
                    as.numeric(test$estimate[1] - test$estimate[2]),
                    test$p.value))
      }
    }
  }
  cat("\n")
}

delong_df <- dplyr::bind_rows(delong_results)

# BH correction applied globally across all scenario x fold x pair comparisons
delong_df$p_adj <- p.adjust(delong_df$p_value, method = "BH")

cat("DeLong test summary (BH-adjusted across all scenario x fold x pair comparisons) :\n")
print(delong_df)

write.csv(delong_df, file.path(output_dir, "05_delong_tests_all_scenarios.csv"), row.names = FALSE)

for (scenario_name in unique(delong_df$scenario)) {
  write.csv(delong_df |> dplyr::filter(scenario == scenario_name),
            file.path(output_dir, sprintf("05_delong_tests_%s.csv", scenario_name)),
            row.names = FALSE)
}

cat("[S5.2] Saved 05_delong_tests_all_scenarios.csv + per-scenario files\n\n")


# -----------------------------------------------------------------------------
# S5.4 — RF vs EN DIRECTION-OF-EFFECT AGREEMENT TABLE, PER SCENARIO
# -----------------------------------------------------------------------------

cat("=== S5.4 : RF vs EN direction-of-effect agreement (per scenario) ===\n")

agreement_all <- list()

for (scenario_name in names(shared_df_all)) {
  
  cat(sprintf("--- Scenario : %s ---\n", scenario_name))
  
  shared_df  <- shared_df_all[[scenario_name]]
  en_imp_all <- dplyr::bind_rows(en_importance[[scenario_name]])
  
  if (is.null(shared_df) || nrow(shared_df) == 0) {
    cat(sprintf("  No shared features found in shared_df for scenario '%s'.\n\n", scenario_name))
    next
  }
  
  direction_rows <- list()
  
  for (feat in shared_df$feature) {
    
    feature_col <- find_species_feature(feat, colnames(X_clr_full))
    
    if (is.na(feature_col)) {
      cat(sprintf("  [%s] Feature not found in X_clr_full — skipping.\n", feat))
      next
    }
    
    for (dg in disease_groups) {
      
      case_idx <- meta$y_label == dg
      ctrl_idx <- meta$y_label == "Control"
      
      diff_mean <- mean(X_clr_full[case_idx, feature_col], na.rm = TRUE) -
        mean(X_clr_full[ctrl_idx, feature_col], na.rm = TRUE)
      rf_direction <- ifelse(diff_mean > 0, "higher_in_cases", "higher_in_controls")
      
      en_row <- en_imp_all |> dplyr::filter(feature == feat, disease_tested == dg)
      en_direction <- if (nrow(en_row) > 0) {
        ifelse(mean(en_row$importance) > 0, "higher_in_cases", "higher_in_controls")
      } else NA
      
      direction_rows[[paste(feat, dg)]] <- data.frame(
        scenario     = scenario_name,
        feature      = feat,
        disease      = dg,
        rf_direction = rf_direction,
        en_direction = en_direction,
        agree        = rf_direction == en_direction
      )
    }
  }
  
  agreement_df <- dplyr::bind_rows(direction_rows)
  print(agreement_df)
  
  write.csv(agreement_df,
            file.path(output_dir, sprintf("05_rf_en_agreement_%s.csv", scenario_name)),
            row.names = FALSE)
  
  agreement_all[[scenario_name]] <- agreement_df
  cat("\n")
}

agreement_all_df <- dplyr::bind_rows(agreement_all)
write.csv(agreement_all_df, file.path(output_dir, "05_rf_en_agreement_all_scenarios.csv"), row.names = FALSE)
cat("[S5.4] Saved 05_rf_en_agreement_[scenario].csv + 05_rf_en_agreement_all_scenarios.csv\n\n")


# -----------------------------------------------------------------------------
# S5.5 — DIFFERENTIAL ABUNDANCE (WILCOXON + FDR) — TAXA ROBUSTNESS CHECK
# -----------------------------------------------------------------------------

cat("=== S5.5 : Differential abundance (Wilcoxon + FDR), per disease ===\n")

da_results <- list()

for (dg in disease_groups) {
  
  case_idx <- meta$y_label == dg
  ctrl_idx <- meta$y_label == "Control"
  
  cat(sprintf("--- %s : %d cases vs %d controls ---\n",
              dg, sum(case_idx), sum(ctrl_idx)))
  
  pvals <- apply(X_clr_full, 2, function(col) {
    tryCatch(wilcox.test(col[case_idx], col[ctrl_idx])$p.value, error = function(e) NA)
  })
  
  effect <- apply(X_clr_full, 2, function(col) {
    mean(col[case_idx], na.rm = TRUE) - mean(col[ctrl_idx], na.rm = TRUE)
  })
  
  da_results[[dg]] <- data.frame(
    feature    = colnames(X_clr_full),
    disease    = dg,
    p_value    = pvals,
    mean_diff  = effect
  )
}

da_df <- dplyr::bind_rows(da_results) |>
  dplyr::group_by(disease) |>
  dplyr::mutate(p_adj = p.adjust(p_value, method = "BH")) |>
  dplyr::ungroup() |>
  dplyr::arrange(disease, p_adj)

cat(sprintf("\nSignificant taxa (BH-FDR < 0.05) per disease :\n"))
print(da_df |> dplyr::filter(p_adj < 0.05) |> dplyr::count(disease))

write.csv(da_df, file.path(output_dir, "05_differential_abundance_taxa.csv"), row.names = FALSE)
cat("[S5.5] Saved 05_differential_abundance_taxa.csv\n\n")

# Cross-check: Map biomarker short names to full taxonomy names for lookup
mapped_biomarkers <- sapply(BIOMARKER_SPECIES, function(sp) find_species_feature(sp, colnames(X_clr_full)))
da_check <- da_df |> dplyr::filter(feature %in% mapped_biomarkers)

cat("Final biomarker candidates — Wilcoxon FDR result :\n")
print(da_check)
cat("\n")


# -----------------------------------------------------------------------------
# S5.6 — EFFECT SIZES (CLIFF'S DELTA) FOR FINAL BIOMARKER CANDIDATES
# -----------------------------------------------------------------------------

cat("=== S5.6 : Effect sizes (Cliff's delta) for final biomarker candidates ===\n")

effect_rows <- list()

for (feat in BIOMARKER_SPECIES) {
  
  feature_col <- find_species_feature(feat, colnames(X_clr_full))
  
  if (is.na(feature_col)) {
    cat(sprintf("  WARNING : '%s' not found in X_clr_full — check exact feature name.\n", feat))
    next
  }
  
  for (dg in disease_groups) {
    case_idx <- meta$y_label == dg
    ctrl_idx <- meta$y_label == "Control"
    
    d <- effsize::cliff.delta(
      X_clr_full[case_idx, feature_col],
      X_clr_full[ctrl_idx, feature_col]
    )
    
    effect_rows[[paste(feat, dg)]] <- data.frame(
      feature      = feat,
      disease      = dg,
      cliffs_delta = d$estimate,
      magnitude    = as.character(d$magnitude)
    )
  }
}

effect_df <- dplyr::bind_rows(effect_rows)
cat("\nCliff's delta per biomarker candidate x disease :\n")
print(effect_df)

write.csv(effect_df, file.path(output_dir, "05_biomarker_effect_sizes.csv"), row.names = FALSE)
cat("[S5.6] Saved 05_biomarker_effect_sizes.csv\n\n")


# =============================================================================
# PART B — HUMAnN METABOLIC PATHWAY INTEGRATION
# =============================================================================

# -----------------------------------------------------------------------------
# S5.7 — LOAD HUMANN PATHWAY ABUNDANCE TABLE
# -----------------------------------------------------------------------------

PATHWAY_FILE <- "data/processed/01_merged_pathways.rds"

cat("=== S5.7 : Loading HUMAnN pathway abundance table (SummarizedExperiment) ===\n")

if (!file.exists(PATHWAY_FILE)) {
  
  cat(sprintf("  File not found at '%s'.\n", PATHWAY_FILE))
  cat("  ADAPT PATHWAY_FILE above to your actual pathway object path, then re-run S5.7 onwards.\n\n")
  pathway_raw <- NULL
  
} else {
  
  pw_se <- readRDS(PATHWAY_FILE)
  
  if (!"pathway_abundance" %in% SummarizedExperiment::assayNames(pw_se)) {
    stop("Expected an assay named 'pathway_abundance' in the SummarizedExperiment — check assayNames(pw_se).")
  }
  
  pw_mat <- SummarizedExperiment::assay(pw_se, "pathway_abundance")
  
  pathway_raw <- as.data.frame(pw_mat) |>
    tibble::rownames_to_column("Pathway")
  
  pathway_raw <- pathway_raw |>
    dplyr::filter(!Pathway %in% c("UNMAPPED", "UNINTEGRATED"),
                  !grepl("^UNMAPPED\\||^UNINTEGRATED\\|", Pathway))
  
  cat(sprintf("  Loaded %d pathway rows (stratified + unstratified) x %d samples\n",
              nrow(pathway_raw), ncol(pathway_raw) - 1))
  cat(sprintf("  Sample ID example from pathway table : %s\n", colnames(pathway_raw)[2]))
  cat(sprintf("  Sample ID example from meta           : %s\n\n", rownames(meta)[1]))
}


# -----------------------------------------------------------------------------
# S5.8 — DIFFERENTIAL PATHWAY ABUNDANCE (UNSTRATIFIED, CLR + WILCOXON + FDR)
# -----------------------------------------------------------------------------

if (!is.null(pathway_raw)) {
  
  cat("=== S5.8 : Differential abundance — unstratified pathways ===\n")
  
  pathway_unstrat <- pathway_raw |> dplyr::filter(!grepl("\\|", Pathway))
  
  path_mat <- pathway_unstrat |>
    tibble::column_to_rownames("Pathway") |>
    as.matrix() |>
    t()
  
  common_samples <- intersect(rownames(path_mat), rownames(meta))
  cat(sprintf("  %d / %d samples matched between pathway table and metadata\n",
              length(common_samples), nrow(path_mat)))
  
  path_mat  <- path_mat[common_samples, , drop = FALSE]
  meta_path <- meta[common_samples, , drop = FALSE]
  
  path_clr <- clr_transform_all(path_mat)
  
  path_da_results <- list()
  
  for (dg in disease_groups) {
    
    case_idx <- meta_path$y_label == dg
    ctrl_idx <- meta_path$y_label == "Control"
    
    pvals <- apply(path_clr, 2, function(col) {
      tryCatch(wilcox.test(col[case_idx], col[ctrl_idx])$p.value, error = function(e) NA)
    })
    
    effect <- apply(path_clr, 2, function(col) {
      mean(col[case_idx], na.rm = TRUE) - mean(col[ctrl_idx], na.rm = TRUE)
    })
    
    path_da_results[[dg]] <- data.frame(
      pathway   = colnames(path_clr),
      disease   = dg,
      p_value   = pvals,
      mean_diff = effect
    )
  }
  
  path_da_df <- dplyr::bind_rows(path_da_results) |>
    dplyr::group_by(disease) |>
    dplyr::mutate(p_adj = p.adjust(p_value, method = "BH")) |>
    dplyr::ungroup() |>
    dplyr::arrange(disease, p_adj)
  
  cat("\nSignificant pathways (BH-FDR < 0.05) per disease :\n")
  print(path_da_df |> dplyr::filter(p_adj < 0.05) |> dplyr::count(disease))
  
  write.csv(path_da_df, file.path(output_dir, "05_pathway_differential_abundance.csv"), row.names = FALSE)
  cat("[S5.8] Saved 05_pathway_differential_abundance.csv\n\n")
  
} else {
  path_da_df <- NULL
}


# -----------------------------------------------------------------------------
# S5.9 — LINKING BIOMARKER TAXA TO THE PATHWAYS THEY CARRY (STRATIFIED)
# -----------------------------------------------------------------------------

if (!is.null(pathway_raw)) {
  
  cat("=== S5.9 : Pathways carried by biomarker species (stratified HUMAnN rows) ===\n")
  
  pathway_strat <- pathway_raw |> dplyr::filter(grepl("\\|", Pathway))
  
  biomarker_links <- list()
  
  for (species in BIOMARKER_SPECIES) {
    
    species_rows <- pathway_strat |> dplyr::filter(grepl(species, Pathway, fixed = TRUE))
    
    if (nrow(species_rows) == 0) {
      cat(sprintf("  [%s] No stratified rows found — check exact species string.\n", species))
      next
    }
    
    species_mat <- species_rows |>
      tibble::column_to_rownames("Pathway") |>
      as.matrix()
    
    mean_contrib <- rowMeans(species_mat, na.rm = TRUE)
    
    biomarker_links[[species]] <- data.frame(
      species           = species,
      pathway           = stringr::str_remove(names(mean_contrib), paste0("\\|.*", species, ".*$")),
      full_row          = names(mean_contrib),
      mean_contribution = mean_contrib
    ) |> dplyr::arrange(dplyr::desc(mean_contribution))
    
    cat(sprintf("  [%s] %d pathways carried, top 10 by mean contribution :\n",
                species, nrow(species_rows)))
    print(head(biomarker_links[[species]][, c("pathway", "mean_contribution")], 10))
  }
  
  biomarker_links_df <- dplyr::bind_rows(biomarker_links)
  
  write.csv(biomarker_links_df, file.path(output_dir, "05_biomarker_pathway_links.csv"), row.names = FALSE)
  cat("[S5.9] Saved 05_biomarker_pathway_links.csv\n\n")
  
} else {
  biomarker_links_df <- NULL
}


# -----------------------------------------------------------------------------
# S5.10 — CROSS-REFERENCING BIOMARKER PATHWAYS WITH DIFFERENTIAL PATHWAYS
# -----------------------------------------------------------------------------

if (!is.null(biomarker_links_df) && !is.null(path_da_df)) {
  
  cat("=== S5.10 : Cross-referencing biomarker pathways with DA pathways ===\n")
  
  sig_pathways <- path_da_df |> dplyr::filter(p_adj < 0.05)
  
  pathway_crossref <- biomarker_links_df |>
    dplyr::inner_join(sig_pathways, by = "pathway") |>
    dplyr::arrange(disease, species, p_adj)
  
  n_unique_pw <- dplyr::n_distinct(pathway_crossref$pathway)
  
  cat(sprintf("  Identified %d unique unstratified pathways carried by biomarker taxa\n", n_unique_pw))
  cat(sprintf("  that are also differentially abundant (BH-FDR < 0.05) in at least one disease group.\n"))
  cat(sprintf("  Total cross-referenced records (species x pathway x disease): %d rows\n\n", nrow(pathway_crossref)))
  
  write.csv(pathway_crossref, file.path(output_dir, "05_biomarker_pathway_crossref.csv"), row.names = FALSE)
  cat("[S5.10] Saved 05_biomarker_pathway_crossref.csv\n\n")
  
} else {
  pathway_crossref <- NULL
}


# -----------------------------------------------------------------------------
# S5.11 — FINAL EXECUTION SUMMARY & CHECK
# -----------------------------------------------------------------------------

cat("=== S5.11 : Script 5 Execution Summary ===\n")
cat(sprintf("  [S5.2]  DeLong pairwise comparisons : %d test records\n", nrow(delong_df)))
cat(sprintf("  [S5.4]  RF vs EN effect direction   : %d agreement records\n", 
            ifelse(exists("agreement_all_df") && !is.null(agreement_all_df), nrow(agreement_all_df), 0)))
cat(sprintf("  [S5.5]  Taxa differential abundance : %d total taxa tested\n", nrow(da_df)))
cat(sprintf("  [S5.6]  Cliff's delta effect sizes  : %d biomarker x disease combinations\n", nrow(effect_df)))

if (!is.null(path_da_df)) {
  cat(sprintf("  [S5.8]  Pathway differential ab.   : %d significant pathways (FDR < 0.05)\n", 
              sum(path_da_df$p_adj < 0.05)))
}
if (!is.null(pathway_crossref)) {
  cat(sprintf("  [S5.10] Biomarker pathway overlap  : %d unique pathways across conditions\n", 
              dplyr::n_distinct(pathway_crossref$pathway)))
}

cat("=== Script 5 downstream analysis completed successfully ===\n")

# -----------------------------------------------------------------------------
# S5.11 — SUMMARY
# -----------------------------------------------------------------------------

cat("=== S5.11 : Summary ===\n")
cat("Files saved to", output_dir, ":\n")
cat("  05_delong_tests_all_scenarios.csv       — pairwise AUROC significance, all scenarios\n")
cat("  05_delong_tests_[scenario].csv          — pairwise AUROC significance, per scenario\n")
cat("  05_rf_en_agreement_[scenario].csv       — direction-of-effect agreement, per scenario\n")
cat("  05_rf_en_agreement_all_scenarios.csv    — direction-of-effect agreement, combined\n")
cat("  05_differential_abundance_taxa.csv      — Wilcoxon+FDR robustness check (taxa)\n")
cat("  05_biomarker_effect_sizes.csv           — Cliff's delta, final biomarker candidates\n")
cat("  05_pathway_differential_abundance.csv   — Wilcoxon+FDR on unstratified HUMAnN pathways\n")
cat("  05_biomarker_pathway_links.csv          — pathways carried by each biomarker species\n")
cat("  05_biomarker_pathways_crossref.csv      — intersection: carried AND diff. abundant\n")
cat("\n(SHAP interpretation intentionally omitted — see header note. RF permutation\n")
cat(" importance + EN SIAMCAT weights, both from Script 4, carry the interpretation.)\n")
cat("\n=== Script 5 complete. Next: Script 6 — biological interpretation & discussion. ===\n")
