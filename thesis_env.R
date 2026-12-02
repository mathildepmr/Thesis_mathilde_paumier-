# =============================================================================
# thesis_env — installation script
# Consolidated packages from Scripts 1 to 6 (data prep, ML, viz, stats)
# =============================================================================

# ---- Bioconductor packages ----
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")

BiocManager::install(c(
  "curatedMetagenomicData",
  "TreeSummarizedExperiment"
), update = TRUE, ask = FALSE)

# ---- CRAN packages (dédupliqués depuis vos 4 scripts) ----
pkgs_cran <- c(
  # data wrangling
  "dplyr", "tidyr", "stringr", "purrr", "tibble", "readr", "arrow",
  # I/O
  "writexl",
  # ML
  "ranger", "glmnet", "e1071", "caret",
  # stats / ecology
  "vegan", "compositions", "effsize", "pROC",
  # viz
  "ggplot2", "patchwork", "scales", "RColorBrewer",
  "ggrepel", "dendextend", "viridis"
)

for (p in pkgs_cran) {
  if (!require(p, quietly = TRUE, character.only = TRUE)) {
    install.packages(p)
  }
}

# ---- Verify that everything loads without conflicts ----
invisible(lapply(c(pkgs_cran, "curatedMetagenomicData", "TreeSummarizedExperiment"),
                 function(p) library(p, character.only = TRUE)))

cat("\n[OK] All packages loaded successfully in thesis_env.\n")
