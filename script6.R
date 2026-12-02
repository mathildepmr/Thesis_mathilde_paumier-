# =============================================================================
# SCRIPT 6 — BIOLOGICAL INTERPRETATION & SYNTHESIS
# Thesis  : Integrative ML of the gut microbiome for cross-disease prediction
# Diseases: CRC (5 cohorts), T2D (2 cohorts), ACVD (1 cohort)
# Author  : Mathilde Paumier
#
# PURPOSE
#   Synthesise the Script 5 outputs into thesis-ready tables, figures and a
#   draft results narrative. No new statistical test is run here.
#
# CONTENT
#   - Model performance synthesis: DeLong results summarised per
#     scenario x disease x model pair (RF vs EN, RF vs SVM, EN vs SVM)
#   - Master biomarker table: Wilcoxon + FDR (direction, adjusted p),
#     Cliff's delta, RF/EN direction agreement per scenario
#   - Pathway summary: biomarker-carried pathways that are also differentially
#     abundant, grouped into functional categories
#   - Draft results narrative (numbers pre-filled, sentences to be edited)
#
# NOTES
#   - Each disease is tested in a single LODO fold, so every
#     scenario x disease x comparison group in S6.2 contains one fold.
#   - BIOMARKER_SPECIES is read from 05_biomarker_effect_sizes.csv (or from
#     the RF/EN agreement table if empty); if both are empty, a default list
#     of two species is used.
#   - Empty Script 5 tables do not stop the script: S6.1 reports them as
#     EMPTY or MISSING, and the corresponding columns of S6.3 are filled with NA.
#
# PIPELINE
#   S6.1  Load Script 5 outputs + define BIOMARKER_SPECIES
#   S6.2  Model performance synthesis (DeLong) + RF vs EN figure
#   S6.3  Master biomarker summary table
#   S6.4  Pathway summary by functional category + figure
#   S6.5  Significant pathway counts per disease + figure
#   S6.6  Draft results narrative
#   S6.7  Summary of saved files
#
# DEPENDS ON (data/processed/)
#   05_delong_tests_all_scenarios.csv
#   05_rf_en_agreement_all_scenarios.csv
#   05_differential_abundance_taxa.csv
#   05_biomarker_effect_sizes.csv
#   05_pathway_differential_abundance.csv
#   05_biomarker_pathway_links.csv
#   05_biomarker_pathway_crossref.csv
#
# OUTPUTS
#   data/processed/
#     S6.2 : 06_model_performance_summary.csv
#     S6.3 : 06_biomarker_summary_table.csv
#     S6.4 : 06_pathway_category_summary.csv
#     S6.6 : 06_results_narrative_draft.txt
#   figures/downstream/
#     S6.2 : 06_rf_vs_en_auroc.png
#     S6.4 : 06_pathway_categories.png
#     S6.5 : 06_significant_pathway_counts.png
# =============================================================================

# -----------------------------------------------------------------------------
# 0. Packages
# -----------------------------------------------------------------------------

pkgs_cran <- c("dplyr", "tidyr", "stringr", "ggplot2", "readr", "tibble", "scales", "forcats")

for (p in pkgs_cran) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

output_dir  <- "data/processed"
figures_dir <- "figures/downstream"
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== SCRIPT 6 : Biological interpretation & discussion ===\n\n")

# -----------------------------------------------------------------------------
# S6.1 — LOAD SCRIPT 5 OUTPUTS
# -----------------------------------------------------------------------------
cat("=== S6.1 : Loading Script 5 outputs ===\n")

safe_read_csv <- function(fname) {
  path <- file.path(output_dir, fname)
  if (!file.exists(path)) {
    cat(sprintf("  MISSING : %s — run Script 5 first.\n", fname))
    return(NULL)
  }
  df <- read.csv(path, stringsAsFactors = FALSE)
  status <- if (nrow(df) == 0) "EMPTY" else sprintf("%d rows", nrow(df))
  cat(sprintf("  [%s] %s\n", fname, status))
  df
}

delong_df           <- safe_read_csv("05_delong_tests_all_scenarios.csv")
agreement_df        <- safe_read_csv("05_rf_en_agreement_all_scenarios.csv")
da_taxa_df          <- safe_read_csv("05_differential_abundance_taxa.csv")
effect_df           <- safe_read_csv("05_biomarker_effect_sizes.csv")
path_da_df          <- safe_read_csv("05_pathway_differential_abundance.csv")
biomarker_links_df   <- safe_read_csv("05_biomarker_pathway_links.csv")
crossref_df          <- safe_read_csv("05_biomarker_pathways_crossref.csv")

# Dynamic retrieval of target species from Script 5 outputs
if (!is.null(effect_df) && nrow(effect_df) > 0) {
  BIOMARKER_SPECIES <- unique(effect_df$feature)
} else if (!is.null(agreement_df) && nrow(agreement_df) > 0) {
  BIOMARKER_SPECIES <- unique(agreement_df$feature)
} else {
  BIOMARKER_SPECIES <- c("s__Streptococcus_salivarius", "s__Roseburia_intestinalis")
}

cat("\nTarget biomarkers:", paste(BIOMARKER_SPECIES, collapse = ", "), "\n\n")

# -----------------------------------------------------------------------------
# S6.2 — MODEL PERFORMANCE SYNTHESIS (DeLong)
# -----------------------------------------------------------------------------
cat("=== S6.2 : Model performance synthesis (DeLong) ===\n")

if (!is.null(delong_df) && nrow(delong_df) > 0) {
  perf_summary <- delong_df |>
    dplyr::group_by(scenario, disease, comparison) |>
    dplyr::summarise(
      n_folds              = dplyr::n(),
      mean_delta_auroc    = mean(delta_auroc, na.rm = TRUE),
      n_significant       = sum(p_adj < 0.05, na.rm = TRUE),
      direction_consistent = length(unique(sign(delta_auroc))) == 1,
      .groups = "drop"
    ) |>
    dplyr::arrange(scenario, disease, comparison)
  
  print(perf_summary)
  write.csv(perf_summary, file.path(output_dir, "06_model_performance_summary.csv"), row.names = FALSE)
  cat("[S6.2] Saved 06_model_performance_summary.csv\n\n")
  
  rf_en <- perf_summary |> dplyr::filter(comparison == "RF_vs_EN")
  if (nrow(rf_en) > 0) {
    p_perf <- ggplot2::ggplot(rf_en, ggplot2::aes(x = disease, y = mean_delta_auroc, fill = scenario)) +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.7), width = 0.6) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
      ggplot2::labs(
        title = "RF vs EN: mean \u0394AUROC per disease and scenario",
        subtitle = "Positive = RF outperforms EN (mean across LODO folds)",
        x = NULL, y = "Mean \u0394AUROC (RF \u2212 EN)", fill = "Scenario"
      ) +
      ggplot2::theme_minimal(base_size = 12)
    
    ggplot2::ggsave(file.path(figures_dir, "06_rf_vs_en_auroc.png"), p_perf, width = 7, height = 5, dpi = 300)
    cat("[S6.2] Saved figure 06_rf_vs_en_auroc.png\n\n")
  }
} else {
  perf_summary <- NULL
  cat("  Skipped : 05_delong_tests_all_scenarios.csv missing or empty.\n\n")
}

# -----------------------------------------------------------------------------
# S6.3 — MASTER BIOMARKER SUMMARY TABLE
# -----------------------------------------------------------------------------

cat("=== S6.3 : Master biomarker summary table ===\n")

agreement_ok <- !is.null(agreement_df) && nrow(agreement_df) > 0
effect_ok    <- !is.null(effect_df) && nrow(effect_df) > 0
da_ok        <- !is.null(da_taxa_df) && nrow(da_taxa_df) > 0

biomarker_summary <- tibble::tibble(
  feature = character(), disease = character(),
  wilcoxon_p_adj = numeric(), wilcoxon_mean_diff = numeric(), wilcoxon_direction = character(),
  cliffs_delta = numeric(), cliffs_magnitude = character(),
  rf_en_agreement_scenarios = character()
)

for (feat in BIOMARKER_SPECIES) {
  
  for (dg in c("CRC", "T2D", "ACVD")) {
    
    # Matching robuste avec grepl
    wx_row <- if (da_ok) {
      da_taxa_df |> dplyr::filter(grepl(feat, feature, fixed = TRUE), disease == dg)
    } else NULL
    
    ef_row <- if (effect_ok) {
      effect_df |> dplyr::filter(grepl(feat, feature, fixed = TRUE), disease == dg)
    } else NULL
    
    ag_rows <- if (agreement_ok) {
      agreement_df |> dplyr::filter(grepl(feat, feature, fixed = TRUE), disease == dg)
    } else NULL
    
    agree_scenarios <- if (!is.null(ag_rows) && nrow(ag_rows) > 0) {
      ag_rows |>
        dplyr::mutate(lbl = sprintf("%s:%s", scenario, ifelse(agree, "agree", "disagree"))) |>
        dplyr::pull(lbl) |>
        paste(collapse = "; ")
    } else NA_character_
    
    biomarker_summary <- biomarker_summary |> dplyr::bind_rows(tibble::tibble(
      feature = feat,
      disease = dg,
      wilcoxon_p_adj     = if (!is.null(wx_row) && nrow(wx_row) > 0) wx_row$p_adj[1] else NA_real_,
      wilcoxon_mean_diff = if (!is.null(wx_row) && nrow(wx_row) > 0) wx_row$mean_diff[1] else NA_real_,
      wilcoxon_direction = if (!is.null(wx_row) && nrow(wx_row) > 0) {
        if (!is.na(wx_row$mean_diff[1])) ifelse(wx_row$mean_diff[1] > 0, "higher_in_cases", "higher_in_controls") else NA_character_
      } else NA_character_,
      cliffs_delta       = if (!is.null(ef_row) && nrow(ef_row) > 0) ef_row$cliffs_delta[1] else NA_real_,
      cliffs_magnitude   = if (!is.null(ef_row) && nrow(ef_row) > 0) ef_row$magnitude[1] else NA_character_,
      rf_en_agreement_scenarios = agree_scenarios
    ))
  }
}

print(biomarker_summary)
write.csv(biomarker_summary, file.path(output_dir, "06_biomarker_summary_table.csv"), row.names = FALSE)
cat("[S6.3] Saved 06_biomarker_summary_table.csv\n\n")

# -----------------------------------------------------------------------------
# S6.4 — PATHWAY NARRATIVE SUMMARY BY CATEGORY
# -----------------------------------------------------------------------------
cat("=== S6.4 : Pathway-level narrative summary ===\n")

if (!is.null(crossref_df) && nrow(crossref_df) > 0) {
  categorize_pathway <- function(desc) {
    desc_l <- tolower(desc)
    dplyr::case_when(
      grepl("nucleotide|adenosine|guanosine|purine|pyrimidine|inosine", desc_l) ~ "Nucleotide biosynthesis/salvage",
      grepl("peptidoglycan|udp-n-acetyl", desc_l)                               ~ "Cell wall (peptidoglycan) biosynthesis",
      grepl("amino acid|valine|isoleucine|threonine|arginine|histidine|tryptophan|lysine|chorismate", desc_l) ~ "Amino acid biosynthesis",
      grepl("coenzyme a|folate|queuosine|s-adenosyl", desc_l)                   ~ "Cofactor biosynthesis",
      grepl("glycolysis|pentose phosphate|glycogen|galactose|starch", desc_l)   ~ "Carbohydrate metabolism",
      grepl("fermentation", desc_l)                                             ~ "Fermentation",
      grepl("phosphatidylglycerol", desc_l)                                     ~ "Lipid biosynthesis",
      TRUE ~ "Other"
    )
  }
  
  pathway_cat_summary <- crossref_df |>
    dplyr::mutate(category = categorize_pathway(pathway)) |>
    dplyr::group_by(species, disease, category) |>
    dplyr::summarise(
      n_pathways     = dplyr::n_distinct(pathway),
      mean_mean_diff = mean(mean_diff, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(species, disease, dplyr::desc(n_pathways))
  
  print(pathway_cat_summary)
  write.csv(pathway_cat_summary, file.path(output_dir, "06_pathway_category_summary.csv"), row.names = FALSE)
  cat("[S6.4] Saved 06_pathway_category_summary.csv\n\n")
  
  p_path <- ggplot2::ggplot(pathway_cat_summary, ggplot2::aes(x = disease, y = n_pathways, fill = category)) +
    ggplot2::geom_col() +
    ggplot2::facet_wrap(~ species) +
    ggplot2::labs(
      title = "Biomarker-carried pathways also differentially abundant, by category",
      x = NULL, y = "Number of pathways", fill = "Functional category"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
  
  ggplot2::ggsave(file.path(figures_dir, "06_pathway_categories.png"), p_path, width = 9, height = 5, dpi = 300)
  cat("[S6.4] Saved figure 06_pathway_categories.png\n\n")
} else {
  pathway_cat_summary <- NULL
  cat("  Skipped : 05_biomarker_pathways_crossref.csv missing or empty.\n\n")
}

# -----------------------------------------------------------------------------
# S6.5 — SIGNIFICANT PATHWAY COUNTS
# -----------------------------------------------------------------------------
cat("=== S6.5 : Significant pathway counts per disease ===\n")

if (!is.null(path_da_df) && nrow(path_da_df) > 0) {
  sig_counts <- path_da_df |>
    dplyr::filter(p_adj < 0.05) |>
    dplyr::count(disease, name = "n_significant_pathways")
  
  print(sig_counts)
  
  p_counts <- ggplot2::ggplot(sig_counts, ggplot2::aes(x = disease, y = n_significant_pathways)) +
    ggplot2::geom_col(fill = "#3B7EA1", width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = n_significant_pathways), vjust = -0.4) +
    ggplot2::labs(
      title = "Significant unstratified pathways per disease (BH-FDR < 0.05)",
      x = NULL, y = "Number of pathways"
    ) +
    ggplot2::theme_minimal(base_size = 12)
  
  ggplot2::ggsave(file.path(figures_dir, "06_significant_pathway_counts.png"), p_counts, width = 6, height = 5, dpi = 300)
  cat("[S6.5] Saved figure 06_significant_pathway_counts.png\n\n")
} else {
  cat("  Skipped : 05_pathway_differential_abundance.csv missing or empty.\n\n")
}

# -----------------------------------------------------------------------------
# S6.6 — AUTOMATED RESULTS NARRATIVE DRAFT
# -----------------------------------------------------------------------------
cat("=== S6.6 : Results narrative draft ===\n")

narrative_lines <- c("=== DRAFT — Results narrative (auto-generated) ===\n")

if (!is.null(perf_summary)) {
  rf_en_lines <- perf_summary |>
    dplyr::filter(comparison == "RF_vs_EN") |>
    dplyr::mutate(txt = sprintf(
      "  - %s / %s : mean \u0394AUROC (RF-EN) = %.3f, %d/%d folds significant (BH-FDR<0.05), direction %s across folds.",
      scenario, disease, mean_delta_auroc, n_significant, n_folds,
      ifelse(direction_consistent, "consistent", "NOT consistent")
    )) |>
    dplyr::pull(txt)
  narrative_lines <- c(narrative_lines, "Model performance (RF vs EN, DeLong test) :", rf_en_lines, "")
}

if (nrow(biomarker_summary) > 0) {
  bm_lines <- biomarker_summary |>
    dplyr::mutate(txt = sprintf(
      "  - %s in %s : Wilcoxon p_adj = %s (%s), Cliff's delta = %s (%s). RF/EN agreement : %s.",
      feature, disease,
      ifelse(is.na(wilcoxon_p_adj), "NA", sprintf("%.2g", wilcoxon_p_adj)),
      ifelse(is.na(wilcoxon_direction), "NA", wilcoxon_direction),
      ifelse(is.na(cliffs_delta), "NA", sprintf("%.3f", cliffs_delta)),
      ifelse(is.na(cliffs_magnitude), "NA", cliffs_magnitude),
      ifelse(is.na(rf_en_agreement_scenarios), "NA", rf_en_agreement_scenarios)
    )) |>
    dplyr::pull(txt)
  narrative_lines <- c(narrative_lines, "Biomarker candidates :", bm_lines, "")
}

if (!is.null(pathway_cat_summary)) {
  top_cat <- pathway_cat_summary |>
    dplyr::group_by(species) |>
    dplyr::slice_max(n_pathways, n = 1, with_ties = FALSE) |>
    dplyr::ungroup()
  
  path_lines <- sprintf(
    "  - %s : dominant functional category among disease-associated carried pathways is '%s' (%d pathways).",
    top_cat$species, top_cat$category, top_cat$n_pathways
  )
  narrative_lines <- c(narrative_lines, "Pathway-level interpretation :", path_lines, "")
}

narrative_text <- paste(narrative_lines, collapse = "\n")
cat(narrative_text)
writeLines(narrative_text, file.path(output_dir, "06_results_narrative_draft.txt"))
cat("\n[S6.6] Saved 06_results_narrative_draft.txt\n\n")

cat("=== Script 6 complete. ===\n")


# -----------------------------------------------------------------------------
# S6.7 — SUMMARY
# -----------------------------------------------------------------------------

cat("=== S6.7 : Summary ===\n")
cat("Files saved to", output_dir, ":\n")
cat("  06_model_performance_summary.csv   — DeLong synthesis per scenario x disease x pair\n")
cat("  06_biomarker_summary_table.csv     — master table : direction, Wilcoxon+FDR, Cliff's delta, RF/EN agreement\n")
cat("  06_pathway_category_summary.csv    — biomarker-carried x diff. abundant pathways, grouped by function\n")
cat("  06_results_narrative_draft.txt     — draft prose with numbers pre-filled\n")
cat("Figures saved to", figures_dir, ":\n")
cat("  06_rf_vs_en_auroc.png / 06_biomarker_effect_sizes.png / 06_pathway_categories.png / 06_significant_pathway_counts.png\n")
cat("\n=== Script 6 complete. ===\n")
