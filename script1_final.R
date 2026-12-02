# =============================================================================
# SCRIPT 1 : Download & Label Cleaning
# Thesis : Integrative ML of gut microbiome for cross-disease prediction
# Diseases : CRC (5 cohorts), T2D (2 cohorts), ACVD (1 cohort)
# Author   : Mathilde Paumier
# =============================================================================

# -----------------------------------------------------------------------------
# 0. Packages
# -----------------------------------------------------------------------------



library(curatedMetagenomicData)
library(TreeSummarizedExperiment)
library(dplyr)
library(purrr)
library(stringr)


# -----------------------------------------------------------------------------
# 1. Define cohorts
# -----------------------------------------------------------------------------

CRC_STUDIES  <- c("YachidaS_2019", "WirbelJ_2018", "ZellerG_2014",
                  "VogtmannE_2016", "YuJ_2015")

T2D_STUDIES  <- c("QinJ_2012", "KarlssonFH_2013")

ACVD_STUDIES <- c("JieZ_2017")

ALL_STUDIES  <- c(CRC_STUDIES, T2D_STUDIES, ACVD_STUDIES)


# -----------------------------------------------------------------------------
# 2. Download relative abundance data and pathways 
# -----------------------------------------------------------------------------

# relative abudnance 

cat("\n[1/6] Downloading CRC datasets (5 cohorts)...\n")
crc_pattern <- paste0(
  "(", paste(CRC_STUDIES, collapse = "|"), ")",
  ".*relative_abundance"
)
crc_data <- curatedMetagenomicData(crc_pattern, dryrun = FALSE)

cat("\n[2/6] Downloading T2D datasets (2 cohorts)...\n")
t2d_pattern <- paste0(
  "(", paste(T2D_STUDIES, collapse = "|"), ")",
  ".*relative_abundance"
)
t2d_data <- curatedMetagenomicData(t2d_pattern, dryrun = FALSE)

cat("\n[3/6] Downloading ACVD dataset (1 cohort)...\n")
acvd_pattern <- paste0(
  "(", paste(ACVD_STUDIES, collapse = "|"), ")",
  ".*relative_abundance"
)
acvd_data <- curatedMetagenomicData(acvd_pattern, dryrun = FALSE)


# download pathways : 


cat("\n[4/6] Downloading CRC pathway abundances (5 cohorts)...\n")
crc_pw_pattern <- paste0(
  "(", paste(CRC_STUDIES, collapse = "|"), ")",
  ".*pathway_abundance"
)
crc_pw <- curatedMetagenomicData(crc_pw_pattern, dryrun = FALSE)

cat("\n[5/6] Downloading T2D pathway abundances (2 cohorts)...\n")
t2d_pw_pattern <- paste0(
  "(", paste(T2D_STUDIES, collapse = "|"), ")",
  ".*pathway_abundance"
)
t2d_pw <- curatedMetagenomicData(t2d_pw_pattern, dryrun = FALSE)

cat("\n[6/6] Downloading ACVD pathway abundances (1 cohort)...\n")
acvd_pw_pattern <- paste0(
  "(", paste(ACVD_STUDIES, collapse = "|"), ")",
  ".*pathway_abundance"
)
acvd_pw <- curatedMetagenomicData(acvd_pw_pattern, dryrun = FALSE)



# -----------------------------------------------------------------------------
# 3. Merge into a single SummarizedExperiment
# -----------------------------------------------------------------------------

cat("\nMerging all datasets...\n")

all_data <- c(crc_data, t2d_data, acvd_data)
merged_se <- mergeData(all_data)

all_pw_data <- c(crc_pw, t2d_pw, acvd_pw)
merged_pw_se <- mergeData(all_pw_data)

cat("Merged SE dimensions:", dim(merged_se), "\n")
# rows = taxa, cols = samples


# -----------------------------------------------------------------------------
# 4. Extract and clean metadata
# -----------------------------------------------------------------------------

cat("\nCleaning metadata...\n")

meta <- as.data.frame(colData(merged_se)) |>
  mutate(
    # Harmonise disease labels
    disease_clean = case_when(
      disease == "CRC"     ~ "CRC",
      disease == "T2D"     ~ "T2D",
      disease == "ACVD"    ~ "ACVD",
      disease == "healthy" ~ "Control",
      TRUE ~ NA_character_
    ),
    # Flag which disease group the study belongs to
    disease_group = case_when(
      study_name %in% CRC_STUDIES  ~ "CRC",
      study_name %in% T2D_STUDIES  ~ "T2D",
      study_name %in% ACVD_STUDIES ~ "ACVD"
    )
  ) |>
  # YuJ_2015 is a CRC study — exclude any non-CRC / non-healthy samples
  mutate(
    disease_clean = case_when(
      study_name == "YuJ_2015" & !disease_clean %in% c("CRC", "healthy") ~ NA_character_,
      TRUE ~ disease_clean
    )
  )

# -----------------------------------------------------------------------------
# 5. Filter : keep only cases + matched healthy controls
# -----------------------------------------------------------------------------

meta_filtered <- meta |>
  filter(!is.na(disease_clean))   # removes ambiguous / comorbidity samples

cat("\nSample counts after label cleaning:\n")
meta_filtered |>
  group_by(study_name, disease_clean) |>
  summarise(n = n(), .groups = "drop") |>
  arrange(disease_clean, desc(n)) |>
  print(n = Inf)

# -----------------------------------------------------------------------------
# 5bis. Supplementary Table S1
# -----------------------------------------------------------------------------

initial_counts <- meta |>
  group_by(study_name) |>
  summarise(initial_N = n(), .groups = "drop")

final_counts <- meta_filtered |>
  group_by(study_name, disease_clean) |>
  summarise(n = n(), .groups = "drop") |>
  tidyr::pivot_wider(names_from = disease_clean, values_from = n, values_fill = 0)

supp_table_S1 <- initial_counts |>
  left_join(
    meta_filtered |> group_by(study_name) |> summarise(final_N = n(), .groups = "drop"),
    by = "study_name"
  ) |>
  mutate(final_N = ifelse(is.na(final_N), 0, final_N),
         excluded_N = initial_N - final_N) |>
  left_join(final_counts, by = "study_name")

print(supp_table_S1, n = Inf)
writexl::write_xlsx(supp_table_S1, "data/processed/SupplementaryTable_S1.xlsx")

# -----------------------------------------------------------------------------
# 6. Apply filter to SE object
# -----------------------------------------------------------------------------

samples_keep <- rownames(meta_filtered)
merged_se_clean <- merged_se[, samples_keep]

# Attach cleaned metadata back to SE
colData(merged_se_clean)$disease_clean  <- meta_filtered$disease_clean
colData(merged_se_clean)$disease_group  <- meta_filtered$disease_group

cat("\nFinal SE dimensions (taxa x samples):", dim(merged_se_clean), "\n")


# -----------------------------------------------------------------------------
# 7. Quick sanity check
# -----------------------------------------------------------------------------

cat("\n--- Sanity Check ---\n")
cat("Studies in final dataset:\n")
print(table(colData(merged_se_clean)$study_name))

cat("\nDisease labels in final dataset:\n")
print(table(colData(merged_se_clean)$disease_clean))

cat("\nAny NA in disease_clean?\n")
print(sum(is.na(colData(merged_se_clean)$disease_clean)))


# -----------------------------------------------------------------------------
# 8. Save
# -----------------------------------------------------------------------------

output_dir <- "data/processed"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(merged_se_clean, file = file.path(output_dir, "01_merged_se_clean.rds"))
saveRDS(merged_pw_se, file.path(output_dir, "01_merged_pathways.rds"))
cat("\n[DONE] Saved to", file.path(output_dir, "01_merged_se_clean.rds"), "\n")
cat("Proceed to Script 2 : QC & Preprocessing\n\n")
cat("\n--- Reproducibility info ---\n")
cat("curatedMetagenomicData version:", as.character(packageVersion("curatedMetagenomicData")), "\n")
writeLines(capture.output(sessionInfo()), "data/processed/sessionInfo.txt")
