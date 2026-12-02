# =============================================================================
# SCRIPT 2  : QC, Preprocessing, Batch Effect Assessment & Correction
# Thesis  : Integrative ML of the gut microbiome for cross-disease prediction
# Diseases: CRC (5 cohorts), T2D (2 cohorts), ACVD (1 cohort)
# Author  : Mathilde Paumier
#
#
# 
#
# Pipeline steps:
#   S1.1-3 - Cohort overview (sample counts, geography, case/control balance)
#   S2.1  - Descriptive statistics
#     a - sparsity
#     b - prevalence vs abundance per taxon (coloured by disease group)
#     c - abundance distribution
#     d - sample abundance sum (indirect read-depth proxy)
#     e - genus-level aggregation of flagged (low prev / high abund) taxa
#     f - heatmap 1: presence/absence of literature markers by disease
#     g - heatmap 2: mean abundance of literature markers by disease
#     h - intra- vs inter-study Aitchison distance (PCoA + boxplot)
#   S2.2  - Pre-filtering PCoA (Bray-Curtis, by study_name)
#   S2.3  - Prevalence & abundance filtering
#   S2.4  - Zero handling (CLR with pseudocount)
#   S2.5  - Batch effect assessment (PCoA + PERMANOVA + betadisper + PC-axis ANOVA)
#   S2.6  - Post-assessment PCoA (disease ellipses, faceted case/control)
#.  S2.7 is an EXPLORATORY / comparison output, not yet plugged into the ML pipeline 
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Packages
# -----------------------------------------------------------------------------

pkgs_cran <- c("dplyr", "tidyr", "stringr", "ggplot2", "patchwork",
               "vegan", "RColorBrewer", "scales", "ggrepel",
               "dendextend", "viridis", "arrow")

invisible(lapply(pkgs_cran, library, character.only = TRUE))

library(SummarizedExperiment)
library(MMUPHin)  

output_dir  <- "post_batch_corr/data/processed"
figures_dir <- "figures/QC"
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir,  recursive = TRUE, showWarnings = FALSE)

# Folder for all batch-correction outputs (kept separate from the main
# pipeline outputs so there is no ambiguity about which files feed Script 4)
batch_corr_dir         <- "post_batch_corr"
batch_corr_figures_dir <- file.path(batch_corr_dir, "figures")
batch_corr_data_dir    <- file.path(batch_corr_dir, "data")
dir.create(batch_corr_figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(batch_corr_data_dir,    recursive = TRUE, showWarnings = FALSE)


# -----------------------------------------------------------------------------
# CLR with pseudocount (used in exploratory steps AND in S2.4/S2.7)
# -----------------------------------------------------------------------------
# Pseudocount strategy: min_nonzero / 2 per sample (sample-specific).
# Rationale: preserves the compositional structure better than a single
# global pseudocount (Gloor et al. 2017, Frontiers in Microbiology).

clr_with_pseudocount <- function(mat) {
  # mat: taxa x samples
  result <- apply(mat, 2, function(x) {
    min_nz   <- min(x[x > 0], na.rm = TRUE)
    pseudo   <- min_nz / 2
    x_pseudo <- x + pseudo
    log(x_pseudo / exp(mean(log(x_pseudo))))
  })
  rownames(result) <- rownames(mat)
  colnames(result) <- colnames(mat)
  return(result)
}


# =============================================================================
# 1. LOAD DATA & BUILD METADATA (single block - was duplicated in v2)
# =============================================================================

cat("\n[LOAD] Reading 01_merged_se_clean.rds ...\n")
se <- readRDS(file.path(output_dir, "01_merged_se_clean.rds"))

abund_raw <- assay(se, "relative_abundance")   # rows = taxa, cols = samples

CRC_STUDIES  <- c("YachidaS_2019", "WirbelJ_2018", "ZellerG_2014",
                  "VogtmannE_2016", "YuJ_2015")
T2D_STUDIES  <- c("QinJ_2012", "KarlssonFH_2013")
ACVD_STUDIES <- c("JieZ_2017")

meta <- as.data.frame(colData(se)) |>
  mutate(
    disease_group = case_when(
      study_name %in% CRC_STUDIES  ~ "CRC",
      study_name %in% T2D_STUDIES  ~ "T2D",
      study_name %in% ACVD_STUDIES ~ "ACVD"
    ),
    case_control = ifelse(disease_clean %in% c("healthy", "Control"), "Control", "Case")
  )

cat("Dimensions (taxa x samples):", dim(abund_raw), "\n")
cat("Studies:", paste(unique(meta$study_name), collapse = ", "), "\n")
cat("Disease labels:", paste(names(table(meta$disease_clean)), collapse = ", "), "\n\n")

is_species <- str_detect(rownames(abund_raw), "\\|s__") &
  !str_detect(rownames(abund_raw), "\\|t__")

abund_sp <- abund_raw[is_species, ]
cat("Species-level taxa retained:", nrow(abund_sp), "\n\n")

disease_colors <- c(
  "CRC"     = "#E84855",
  "T2D"     = "#3A86FF",
  "ACVD"    = "#FF9F1C",
  "Control" = "#57CC99"
)


# =============================================================================
# 1.1 - Cases vs healthy controls across cohorts
# =============================================================================

cat("=== A1: Cohort overview barplot ===\n")

a1_data <- meta |>
  dplyr::count(study_name, disease_clean) |>
  mutate(disease_clean = factor(disease_clean, levels = c("CRC", "T2D", "ACVD", "Control")))

cohort_order <- meta |>
  dplyr::count(study_name, name = "total") |>
  arrange(total) |>
  pull(study_name)

a1_data <- a1_data |> mutate(study_name = factor(study_name, levels = cohort_order))

a1_labels <- a1_data |>
  group_by(study_name) |>
  arrange(disease_clean) |>
  mutate(cumsum_n = cumsum(n), label_x = cumsum_n - n / 2) |>
  ungroup()

total_samples <- nrow(meta)
n_cohorts     <- length(unique(meta$study_name))
n_diseases    <- length(unique(meta$disease_clean[meta$disease_clean != "healthy"]))

p_A1 <- ggplot(a1_data, aes(x = study_name, y = n, fill = disease_clean)) +
  geom_bar(stat = "identity") +
  geom_text(data = a1_labels, aes(x = study_name, y = label_x, label = n),
            size = 3, color = "white", fontface = "bold") +
  scale_fill_manual(values = disease_colors, name = "Disease") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  coord_flip() +
  labs(title = "A1 - Cases vs healthy controls across cohorts",
       subtitle = sprintf("%d samples | %d cohorts | %d disease groups",
                          total_samples, n_cohorts, n_diseases),
       x = NULL, y = "Number of samples") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank())

print(p_A1)
ggsave(file.path(figures_dir, "A1_cohort_overview.pdf"), p_A1, width = 8, height = 5)
ggsave(file.path(figures_dir, "A1_cohort_overview.png"), p_A1, width = 8, height = 5, dpi = 300)
cat("[A1] Saved.\n\n")


# =============================================================================
# 1.2 - Geographic origin of samples by cohort
# =============================================================================

cat("=== A2: Geographic origin heatmap ===\n")

country_col <- intersect(c("country", "Country", "geo_loc_name"), colnames(meta))[1]

if (is.na(country_col)) {
  cat("WARNING: no country column found in metadata. Skipping A2.\n\n")
} else {
  
  a2_data <- meta |>
    rename(country = all_of(country_col)) |>
    filter(!is.na(country)) |>
    dplyr::count(study_name, country) |>
    group_by(study_name) |>
    mutate(pct = n / sum(n) * 100) |>
    ungroup()
  
  country_order <- a2_data |>
    group_by(country) |>
    summarise(total = sum(n)) |>
    arrange(desc(total)) |>
    pull(country)
  
  a2_data <- a2_data |>
    mutate(country = factor(country, levels = rev(country_order)),
           study_name = factor(study_name, levels = cohort_order))
  
  p_A2 <- ggplot(a2_data, aes(x = study_name, y = country, fill = pct)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = ifelse(pct >= 1, paste0(round(pct), "%"), "")),
              size = 3, color = "white", fontface = "bold") +
    scale_fill_gradient(low = "#D6E8F5", high = "#1B4F72", name = "% samples",
                        limits = c(0, 100), breaks = c(25, 50, 75, 100)) +
    scale_x_discrete(position = "bottom") +
    labs(title = "A2 - Geographic origin of samples by cohort", x = NULL, y = NULL) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank(), legend.position = "right")
  
  print(p_A2)
  ggsave(file.path(figures_dir, "A2_geographic.pdf"), p_A2, width = 9, height = 6)
  ggsave(file.path(figures_dir, "A2_geographic.png"), p_A2, width = 9, height = 6, dpi = 300)
  cat("[A2] Saved.\n\n")
}


# =============================================================================
# 1.3 - Cases vs Controls per cohort, faceted by disease group
# =============================================================================

cat("=== A3: Cases vs Controls per cohort ===\n")

a3_data <- meta |>
  dplyr::count(disease_group, study_name, case_control) |>
  mutate(case_control  = factor(case_control, levels = c("Case", "Control")),
         disease_group = factor(disease_group, levels = c("ACVD", "CRC", "T2D")))

a3_cohort_order <- meta |>
  dplyr::count(disease_group, study_name, name = "total") |>
  arrange(disease_group, total) |>
  pull(study_name)

a3_data <- a3_data |> mutate(study_name = factor(study_name, levels = a3_cohort_order))

p_A3 <- ggplot(a3_data, aes(x = study_name, y = n, fill = case_control)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  geom_text(aes(label = n), position = position_dodge(width = 0.7),
            vjust = -0.4, size = 3, color = "grey30") +
  scale_fill_manual(values = c("Case" = "#2E86AB", "Control" = "#A8DADC"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  facet_grid(. ~ disease_group, scales = "free_x", space = "free_x") +
  labs(title = "A3 - Cases vs Controls per cohort", x = NULL, y = "Number of samples") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        legend.position = "bottom", panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold"))

print(p_A3)
ggsave(file.path(figures_dir, "A3_cases_vs_controls.pdf"), p_A3, width = 10, height = 5)
ggsave(file.path(figures_dir, "A3_cases_vs_controls.png"), p_A3, width = 10, height = 5, dpi = 300)
cat("[A3] Saved.\n\n")

cat("[DONE] All cohort overview figures saved to", figures_dir, "\n\n")


# =============================================================================
# S2.1a - SPARSITY
# =============================================================================

cat("=== S2.1a: Sparsity ===\n")

n_taxa    <- nrow(abund_sp)
n_samples <- ncol(abund_sp)

global_sparsity <- sum(abund_sp == 0) / (n_taxa * n_samples)
cat(sprintf("Global sparsity: %.1f%% zeros\n", global_sparsity * 100))

per_sample_sparsity <- colMeans(abund_sp == 0)
cat(sprintf("Per-sample sparsity: median = %.1f%%, range [%.1f%% - %.1f%%]\n\n",
            median(per_sample_sparsity) * 100,
            min(per_sample_sparsity) * 100,
            max(per_sample_sparsity) * 100))


# =============================================================================
# S2.1b - PREVALENCE VS ABUNDANCE PER TAXON (coloured by disease group)
# =============================================================================
# NOTE: v2 had two versions of this plot (plain grey, then disease-coloured).
# Keeping only the disease-coloured version here since it is a strict
# superset of the information in the plain one.

cat("=== S2.1b: Prevalence vs abundance per taxon ===\n")

taxon_prevalence <- rowMeans(abund_sp > 0)
taxon_mean_abund <- rowMeans(abund_sp)
taxon_max_abund  <- apply(abund_sp, 1, max)

taxon_stats <- data.frame(
  taxon      = rownames(abund_sp),
  prevalence = taxon_prevalence,
  mean_abund = taxon_mean_abund,
  max_abund  = taxon_max_abund
) |>
  mutate(
    low_prev_high_abund = prevalence < 0.05 & max_abund > 0.01,
    flag_label = ifelse(low_prev_high_abund, str_extract(taxon, "s__[^|]+$"), NA_character_)
  )

top_flagged_taxa <- taxon_stats |>
  filter(low_prev_high_abund) |>
  slice_max(max_abund, n = 15) |>
  pull(taxon)

taxon_stats <- taxon_stats |>
  mutate(flag_label_top = ifelse(taxon %in% top_flagged_taxa, flag_label, NA_character_))

cat(sprintf("Taxa with prevalence < 5%% but max abundance > 1%%: %d\n\n",
            sum(taxon_stats$low_prev_high_abund, na.rm = TRUE)))

cat("Top 10 taxa by prevalence:\n")
taxon_stats |> arrange(desc(prevalence)) |> head(10) |>
  select(taxon, prevalence, mean_abund) |> print()

cat("\nTop 10 low-prevalence / high-abundance taxa (flagged):\n")
taxon_stats |> filter(low_prev_high_abund) |>
  arrange(desc(max_abund)) |> head(10) |>
  select(taxon, prevalence, mean_abund, max_abund) |> print()
cat("\n")

disease_groups <- unique(meta$disease_group)

prev_by_disease <- sapply(disease_groups, function(dg) {
  samples_dg <- rownames(meta)[meta$disease_group == dg]
  rowMeans(abund_sp[, samples_dg, drop = FALSE] > 0)
})
colnames(prev_by_disease) <- disease_groups

taxon_stats$dominant_disease <- apply(prev_by_disease, 1, function(x) {
  if (all(x == 0)) return("None")
  names(which.max(x))
})

p_prev_abund <- ggplot(taxon_stats,
                       aes(x = prevalence, y = mean_abund,
                           color = dominant_disease, shape = low_prev_high_abund)) +
  geom_point(alpha = 0.55, size = 1.4) +
  geom_text_repel(aes(label = flag_label_top), size = 2.5, max.overlaps = 20,
                  na.rm = TRUE, box.padding = 0.4, segment.size = 0.3) +
  scale_y_log10(labels = label_scientific()) +
  scale_color_manual(values = disease_colors, name = "Highest prevalence in") +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17),
                     labels = c("Standard taxon", "Low prev / High abund (flagged)"), name = "") +
  geom_vline(xintercept = 0.02, linetype = "dashed", color = "grey30", linewidth = 0.7) +
  annotate("text", x = 0.024, y = max(taxon_stats$mean_abund, na.rm = TRUE),
           label = "2% threshold", hjust = 0, vjust = 1, size = 3, color = "grey30") +
  labs(title = "S2.1b - Prevalence vs mean abundance per taxon",
       subtitle = "Colour = disease group with highest prevalence | Triangle = flagged | Top 15 labeled",
       x = "Prevalence (fraction of samples > 0)",
       y = "Mean relative abundance (log10)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", legend.box = "vertical")

print(p_prev_abund)
ggsave(file.path(figures_dir, "S2.1b_prevalence_vs_abundance_by_disease.png"),
       p_prev_abund, width = 9, height = 6, dpi = 300)
cat("[S2.1b] Saved.\n\n")


# =============================================================================
# S2.1c - ABUNDANCE DISTRIBUTION
# =============================================================================

cat("=== S2.1c: Abundance distribution ===\n")

p_abund_dist <- ggplot(taxon_stats, aes(x = mean_abund)) +
  geom_histogram(bins = 80, fill = "#2E86AB", color = "white", linewidth = 0.2) +
  scale_x_log10(labels = label_scientific()) +
  labs(title = "S2.1c - Distribution of mean relative abundance per taxon",
       subtitle = sprintf("%d species-level taxa, %d samples", n_taxa, n_samples),
       x = "Mean relative abundance (log10 scale)", y = "Number of taxa") +
  theme_bw(base_size = 12)

print(p_abund_dist)
ggsave(file.path(figures_dir, "S2.1c_abundance_distribution.png"),
       p_abund_dist, width = 8, height = 5, dpi = 300)
cat("[S2.1c] Saved.\n\n")


# =============================================================================
# S2.1d - SAMPLE ABUNDANCE SUM (indirect read-depth proxy)
# =============================================================================

cat("=== S2.1d: Sample abundance sum ===\n")

sample_sum <- colSums(abund_sp)
cat(sprintf("Abundance sum per sample: median = %.4f, range [%.4f - %.4f]\n\n",
            median(sample_sum), min(sample_sum), max(sample_sum)))

meta$sample_sum <- sample_sum[rownames(meta)]

p_sample_sum <- ggplot(meta, aes(x = study_name, y = sample_sum, fill = study_name)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.8) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "black") +
  scale_fill_brewer(palette = "Set3") +
  labs(title = "S2.1d - Sum of relative abundances per sample",
       subtitle = "Expected value ~100 - outliers may indicate QC issues",
       x = "Study", y = "Sum of relative abundances") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "none")

print(p_sample_sum)
ggsave(file.path(figures_dir, "S2.1d_sample_abundance_sum.png"),
       p_sample_sum, width = 10, height = 5, dpi = 300)
cat("[S2.1d] Saved.\n\n")


# =============================================================================
# S2.1e - GENUS-LEVEL AGGREGATION OF FLAGGED TAXA (data-driven)
# =============================================================================

cat("=== S2.1e: Genus-level aggregation of flagged taxa ===\n")

genus_flag_summary <- taxon_stats |>
  filter(low_prev_high_abund) |>
  mutate(genus = str_extract(taxon, "g__[^|]+")) |>
  filter(!is.na(genus)) |>
  group_by(genus) |>
  summarise(n_species_flagged = n(),
            mean_prevalence   = mean(prevalence),
            mean_max_abund    = mean(max_abund),
            .groups = "drop") |>
  arrange(desc(n_species_flagged))

cat(sprintf("Total flagged taxa (low prevalence / high abundance): %d\n",
            sum(taxon_stats$low_prev_high_abund, na.rm = TRUE)))
cat(sprintf("These belong to %d distinct genera.\n\n", nrow(genus_flag_summary)))
cat("Top 20 genera by number of flagged species:\n")
print(genus_flag_summary |> head(20))

write.csv(genus_flag_summary, file.path(output_dir, "02_genus_flag_summary.csv"),
          row.names = FALSE)
cat("[S2.1e] Saved.\n\n")


# =============================================================================
# S2.1f - HEATMAP 1: presence/absence of literature markers by disease
# =============================================================================
# Markers: well-documented species from the CRC/T2D/ACVD literature.
# Presence threshold: prevalence >= PRESENCE_THRESHOLD within the disease
# group -> binarised 0/1. Computed on abund_sp (BEFORE S2.3 filtering) to
# avoid losing rare/disease-specific markers. Uses the same species list as
# Heatmap 2 (S2.1g) so both figures are directly comparable.

cat("=== S2.1f: Heatmap of literature markers - presence/absence ===\n")

PRESENCE_THRESHOLD <- 0.10  # adjustable here

marker_list <- list(
  CRC  = c("Fusobacterium nucleatum", "Parvimonas micra",
           "Peptostreptococcus stomatis", "Solobacterium moorei", "Gemella morbillorum"),
  T2D  = c("Akkermansia muciniphila", "Roseburia intestinalis",
           "Faecalibacterium prausnitzii", "Escherichia coli", "Clostridium clostridioforme"),
  ACVD = c("Enterococcus faecalis", "Streptococcus anginosus",
           "Klebsiella pneumoniae", "Ruminococcus gnavus")
)

markers_df <- do.call(rbind, lapply(names(marker_list), function(dg) {
  data.frame(disease = dg, marker = marker_list[[dg]], stringsAsFactors = FALSE)
})) |>
  mutate(species_pattern = paste0("s__", str_replace_all(marker, " ", "_")))

find_taxon_row <- function(pattern, abund_mat) {
  hit <- rownames(abund_mat)[str_detect(rownames(abund_mat), fixed(paste0("|", pattern)))]
  if (length(hit) == 0) return(NA_character_)
  hit[1]  # if several strains/variants match, keep the first one
}

markers_df$taxon_row <- sapply(markers_df$species_pattern, find_taxon_row, abund_mat = abund_sp)

missing_markers <- markers_df |> filter(is.na(taxon_row))
if (nrow(missing_markers) > 0) {
  cat("WARNING: markers not found in the taxonomy table:\n")
  print(missing_markers |> select(disease, marker))
  cat("(check spelling / taxonomic synonyms - excluded from the heatmaps)\n\n")
}

markers_df <- markers_df |> filter(!is.na(taxon_row))

marker_prev_matrix <- sapply(disease_groups, function(dg) {
  samples_dg <- rownames(meta)[meta$disease_group == dg]
  sapply(markers_df$taxon_row, function(tx) mean(abund_sp[tx, samples_dg] > 0))
})
rownames(marker_prev_matrix) <- markers_df$marker
colnames(marker_prev_matrix) <- disease_groups

marker_presence_matrix <- (marker_prev_matrix >= PRESENCE_THRESHOLD) * 1

heatmap1_df <- as.data.frame(t(marker_presence_matrix)) |>
  mutate(disease = rownames(t(marker_presence_matrix))) |>
  tidyr::pivot_longer(-disease, names_to = "marker", values_to = "present") |>
  mutate(marker  = factor(marker, levels = markers_df$marker),
         disease = factor(disease, levels = c("CRC", "T2D", "ACVD")))

p_heatmap1 <- ggplot(heatmap1_df, aes(x = marker, y = disease, fill = factor(present))) +
  geom_tile(color = "white", linewidth = 0.6) +
  scale_fill_manual(values = c("0" = "#EAEAEA", "1" = "#2E86AB"),
                    labels = c("Absent (< threshold)", "Present (>= threshold)"), name = NULL) +
  labs(title = "S2.1f - Heatmap 1: presence/absence of literature markers by disease",
       subtitle = sprintf("Same species as Heatmap 2 (S2.1g) | Presence threshold = prevalence >= %.0f%% within group",
                          PRESENCE_THRESHOLD * 100),
       x = "Marker (CRC / T2D / ACVD literature)", y = "Disease group") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1), legend.position = "bottom")

print(p_heatmap1)
ggsave(file.path(figures_dir, "S2.1f_heatmap_markers_presence.png"),
       p_heatmap1, width = 11, height = 4.5, dpi = 300)
cat("[S2.1f] Saved.\n\n")


# =============================================================================
# S2.1g - HEATMAP 2: mean abundance of literature markers by disease
# =============================================================================
# Markers in Y (left), diseases in X (bottom), colour = mean abundance
# (mean computed over ALL samples in the group, cases + controls, log10 for
# colour readability).

cat("=== S2.1g: Heatmap of literature markers - mean abundance ===\n")

marker_abund_matrix <- sapply(disease_groups, function(dg) {
  samples_dg <- rownames(meta)[meta$disease_group == dg]
  sapply(markers_df$taxon_row, function(tx) mean(abund_sp[tx, samples_dg]))
})
rownames(marker_abund_matrix) <- markers_df$marker
colnames(marker_abund_matrix) <- disease_groups

heatmap2_df <- as.data.frame(marker_abund_matrix) |>
  mutate(marker = rownames(marker_abund_matrix)) |>
  tidyr::pivot_longer(-marker, names_to = "disease", values_to = "mean_abund") |>
  mutate(marker    = factor(marker, levels = rev(markers_df$marker)),
         disease   = factor(disease, levels = c("CRC", "T2D", "ACVD")),
         log_abund = log10(mean_abund + 1e-6))

p_heatmap2 <- ggplot(heatmap2_df, aes(x = disease, y = marker, fill = log_abund)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.4f", mean_abund)), size = 2.8, color = "black") +
  scale_fill_gradientn(colours = c("#2166AC", "#67A9CF", "#F7F7F7", "#F4A582", "#B2182B"),
                       name = "log10(mean\nrelative abundance)") +
  labs(title = "S2.1g - Heatmap 2: mean abundance of literature markers by disease",
       subtitle = "Colour = log10(mean relative abundance) | red = more abundant, blue = less abundant | value = raw relative abundance",
       x = "Disease group", y = "Marker (species)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "right")

print(p_heatmap2)
ggsave(file.path(figures_dir, "S2.1g_heatmap_markers_abundance.png"),
       p_heatmap2, width = 8, height = 6, dpi = 300)
cat("[S2.1g] Saved.\n\n")


# =============================================================================
# S2.1h - INTRA- VS INTER-STUDY DISTANCES (replaces the dendrogram)
# =============================================================================
# Purpose: same question as the old dendrogram (are samples clustering by
# study rather than by biology?), shown as (i) a PCoA and (ii) a boxplot of
# pairwise distances - this scales better to 8 cohorts than a dendrogram.
#
# CLR here is computed on raw species data (abund_sp) - EXPLORATORY ONLY,
# not the same CLR object as S2.4 (post-filtering, used for the official
# batch assessment in S2.5 and for the ML pipeline).
#
# RECONSTRUCTION NOTE: this replaces a version co-developed in a separate
# session that is not available in this context - check it matches what
# you expect before using it in the thesis.

cat("=== S2.1h: Intra- vs inter-study Aitchison distances ===\n")

abund_clr_explo <- clr_with_pseudocount(abund_sp)
ait_dist_explo  <- dist(t(abund_clr_explo), method = "euclidean")

pcoa_explo <- cmdscale(ait_dist_explo, k = 2, eig = TRUE)
var_explained_explo <- round(pcoa_explo$eig[1:2] / sum(abs(pcoa_explo$eig)) * 100, 1)

pcoa_explo_df <- data.frame(
  PC1 = pcoa_explo$points[, 1],
  PC2 = pcoa_explo$points[, 2],
  study_name = meta[rownames(pcoa_explo$points), "study_name"]
)

p_pcoa_explo <- ggplot(pcoa_explo_df, aes(x = PC1, y = PC2, color = study_name)) +
  geom_point(alpha = 0.7, size = 1.6) +
  scale_color_brewer(palette = "Set1", name = "Study") +
  labs(title = "S2.1h - PCoA (Aitchison, raw species data) by study",
       subtitle = "Exploratory - before prevalence/abundance filtering",
       x = sprintf("PC1 (%.1f%%)", var_explained_explo[1]),
       y = sprintf("PC2 (%.1f%%)", var_explained_explo[2])) +
  theme_bw(base_size = 12)

dist_mat  <- as.matrix(ait_dist_explo)
study_vec <- meta[rownames(dist_mat), "study_name"]
pairs_idx <- which(upper.tri(dist_mat), arr.ind = TRUE)

pair_df <- data.frame(
  dist       = dist_mat[pairs_idx],
  same_study = study_vec[pairs_idx[, 1]] == study_vec[pairs_idx[, 2]]
) |>
  mutate(group = ifelse(same_study, "Intra-study", "Inter-study"))

wilcox_p <- wilcox.test(dist ~ group, data = pair_df)$p.value

p_intra_inter <- ggplot(pair_df, aes(x = group, y = dist, fill = group)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85) +
  scale_fill_manual(values = c("Intra-study" = "#57CC99", "Inter-study" = "#E84855"), guide = "none") +
  annotate("text", x = 1.5, y = max(pair_df$dist) * 1.02,
           label = sprintf("Wilcoxon p %s", ifelse(wilcox_p < 0.001, "< 0.001",
                                                   sprintf("= %.3f", wilcox_p))),
           size = 3.3, color = "grey30") +
  labs(title = "S2.1h - Intra- vs inter-study Aitchison distances",
       subtitle = "Larger gap = stronger batch effect (raw species data, exploratory)",
       x = NULL, y = "Aitchison distance") +
  theme_bw(base_size = 12)

p_S2.1h <- p_pcoa_explo + p_intra_inter + plot_layout(ncol = 2)
print(p_S2.1h)
ggsave(file.path(figures_dir, "S2.1h_intra_inter_study_distance.png"),
       p_S2.1h, width = 13, height = 5.5, dpi = 300)
cat("[S2.1h] Saved.\n\n")

cat("[DONE] S2.1 descriptive statistics complete.\n\n")


# =============================================================================
# S2.2 - PRE-FILTERING PCoA (Bray-Curtis, coloured by study_name)
# =============================================================================

cat("=== S2.2: Pre-filtering PCoA (Bray-Curtis by study_name) ===\n")

abund_t      <- t(abund_sp)
bc_dist_pre  <- vegdist(abund_t, method = "bray")
pcoa_pre     <- cmdscale(bc_dist_pre, k = 2, eig = TRUE)
var_explained_pre <- round(pcoa_pre$eig[1:2] / sum(abs(pcoa_pre$eig)) * 100, 1)

pcoa_pre_df <- data.frame(
  PC1        = pcoa_pre$points[, 1],
  PC2        = pcoa_pre$points[, 2],
  study_name = meta[rownames(pcoa_pre$points), "study_name"],
  disease    = meta[rownames(pcoa_pre$points), "disease_clean"]
)

p_pcoa_pre_study <- ggplot(pcoa_pre_df, aes(x = PC1, y = PC2, color = study_name)) +
  geom_point(alpha = 0.7, size = 1.8) +
  scale_color_brewer(palette = "Set1", name = "Study") +
  labs(title = "S2.2 - PCoA - Bray-Curtis (pre-filtering)",
       subtitle = "Coloured by study - distinct clusters = strong batch effect",
       x = sprintf("PC1 (%.1f%%)", var_explained_pre[1]),
       y = sprintf("PC2 (%.1f%%)", var_explained_pre[2])) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right")

print(p_pcoa_pre_study)
ggsave(file.path(figures_dir, "S2.2_PCoA_prefilter_study.png"),
       p_pcoa_pre_study, width = 9, height = 6, dpi = 300)
cat("[S2.2] Saved.\n\n")


# =============================================================================
# S2.3 - PREVALENCE & ABUNDANCE FILTERING
# =============================================================================

cat("=== S2.3: Prevalence & abundance filtering ===\n")

candidate_thresholds <- c(0.01, 0.02, 0.05, 0.10)

threshold_comparison <- data.frame(
  threshold = candidate_thresholds,
  n_taxa_retained = sapply(candidate_thresholds, function(t) {
    sum(taxon_stats$prevalence >= t & taxon_stats$mean_abund >= 1e-4)
  }),
  n_flagged_rescued_naturally = sapply(candidate_thresholds, function(t) {
    sum(taxon_stats$low_prev_high_abund & taxon_stats$prevalence >= t)
  })
)

print(threshold_comparison)
write.csv(threshold_comparison, file.path(output_dir, "02_prevalence_threshold_comparison.csv"),
          row.names = FALSE)

PREV_THRESHOLD  <- 0.02
ABUND_THRESHOLD <- 1e-4

prev_pass  <- taxon_prevalence >= PREV_THRESHOLD
abund_pass <- taxon_mean_abund >= ABUND_THRESHOLD
keep_taxa  <- prev_pass & abund_pass

cat(sprintf("Taxa before filtering: %d\n", n_taxa))
cat(sprintf("  Fail prevalence < 2%%       : %d\n", sum(!prev_pass)))
cat(sprintf("  Fail mean abundance < 1e-4 : %d\n", sum(!abund_pass)))
cat(sprintf("  Fail both                  : %d\n", sum(!prev_pass & !abund_pass)))
cat(sprintf("Taxa retained after filtering: %d\n\n", sum(keep_taxa)))

flagged_removed <- taxon_stats |>
  filter(low_prev_high_abund) |>
  filter(prevalence < PREV_THRESHOLD)

if (nrow(flagged_removed) > 0) {
  cat("WARNING: the following flagged taxa (low prevalence, high max abundance)\n")
  cat("are removed by the prevalence filter. Review manually:\n")
  print(flagged_removed |> select(taxon, prevalence, mean_abund, max_abund))
  cat("These could be disease-specific taxa worth keeping. Consider:\n")
  cat("  - Lowering PREV_THRESHOLD for these taxa specifically\n")
  cat("  - OR flagging them in the discussion as excluded rare biomarkers\n\n")
} else {
  cat("OK: no flagged high-abundance taxa lost by prevalence filtering.\n\n")
}

abund_filtered <- abund_sp[keep_taxa, ]
cat(sprintf("Filtered matrix: %d taxa x %d samples\n\n",
            nrow(abund_filtered), ncol(abund_filtered)))


# =============================================================================
# S2.4 - ZERO HANDLING: CLR TRANSFORMATION WITH PSEUDOCOUNT
# =============================================================================

cat("=== S2.4: CLR transformation with pseudocount ===\n")
cat("Applying sample-specific pseudocount = min_nonzero(sample) / 2 ...\n")

abund_clr <- clr_with_pseudocount(abund_filtered)

cat(sprintf("CLR matrix: %d taxa x %d samples\n", nrow(abund_clr), ncol(abund_clr)))
cat(sprintf("CLR value range: [%.3f, %.3f]\n\n", min(abund_clr), max(abund_clr)))

clr_col_sums <- colSums(abund_clr)
cat(sprintf("CLR column sums (should be ~0): median = %.6f, max abs = %.6f\n\n",
            median(clr_col_sums), max(abs(clr_col_sums))))


# =============================================================================
# S2.5 - BATCH EFFECT ASSESSMENT
# =============================================================================
# Three-tool approach: PCoA visualisation + PERMANOVA + betadisper.
# We assess the batch effect WITHOUT correcting it first - correction
# (MMUPHin) is applied in S2.7, further down.
#
# NOTE: the post-filtering PCoA is plotted ONCE here, with convex hulls per
# study directly (v2 plotted it twice: once plain in S2.5, once with hulls
# in S2.6 - same coordinates, redundant).

cat("=== S2.5: Batch effect assessment ===\n")

abund_clr_t <- t(abund_clr)
ait_dist    <- dist(abund_clr_t, method = "euclidean")

pcoa_clr <- cmdscale(ait_dist, k = 2, eig = TRUE, add = TRUE)
var_explained_clr <- round(pcoa_clr$eig[1:2] / sum(abs(pcoa_clr$eig)) * 100, 1)

pcoa_clr_df <- data.frame(
  PC1           = pcoa_clr$points[, 1],
  PC2           = pcoa_clr$points[, 2],
  study_name    = meta[rownames(pcoa_clr$points), "study_name"],
  disease       = meta[rownames(pcoa_clr$points), "disease_clean"],
  disease_group = meta[rownames(pcoa_clr$points), "disease_group"],
  case_control  = meta[rownames(pcoa_clr$points), "case_control"]
)

cat("Running PERMANOVA (adonis2): study_name | disease_clean ...\n")

meta_perm <- meta[rownames(abund_clr_t), ]

set.seed(42)
perm_result <- adonis2(
  ait_dist ~ disease_clean + study_name,
  data = meta_perm, permutations = 999, by = "margin"
)

cat("\nPERMANOVA results:\n")
print(perm_result)

r2_study   <- perm_result["study_name",   "R2"]
r2_disease <- perm_result["disease_clean", "R2"]
p_study    <- perm_result["study_name",   "Pr(>F)"]

cat(sprintf("\n  R2 study_name    = %.3f (%.1f%% of variance)\n", r2_study, r2_study * 100))
cat(sprintf("  R2 disease_clean = %.3f (%.1f%% of variance)\n", r2_disease, r2_disease * 100))
cat(sprintf("  p-value study_name = %.4f\n\n", p_study))

# Single post-filtering PCoA, with convex hulls per study
hull_study <- do.call(rbind, lapply(split(pcoa_clr_df, pcoa_clr_df$study_name), function(df) {
  df[chull(df$PC1, df$PC2), ]
}))

p_pcoa_study <- ggplot(pcoa_clr_df, aes(x = PC1, y = PC2, color = study_name)) +
  geom_polygon(data = hull_study, aes(fill = study_name, group = study_name),
               alpha = 0.08, color = NA) +
  geom_point(alpha = 0.75, size = 1.8) +
  scale_color_brewer(palette = "Set1", name = "Study") +
  scale_fill_brewer(palette = "Set1", guide = "none") +
  annotate("text", x = Inf, y = Inf,
           label = sprintf("PERMANOVA R2(study) = %.1f%%\np = %.4f", r2_study * 100, p_study),
           hjust = 1.1, vjust = 1.5, size = 3.5, color = "grey30") +
  labs(title = "S2.5 - PCoA - Aitchison distance (CLR, post-filtering)",
       subtitle = "Coloured by study_name | convex hulls per study | before batch correction",
       x = sprintf("PC1 (%.1f%%)", var_explained_clr[1]),
       y = sprintf("PC2 (%.1f%%)", var_explained_clr[2])) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right")

print(p_pcoa_study)
ggsave(file.path(figures_dir, "S2.5a_PCoA_by_study.png"),
       p_pcoa_study, width = 9, height = 6, dpi = 300)

cat("Running betadisper on study_name ...\n")
bd_study  <- betadisper(ait_dist, group = meta_perm$study_name)
bd_anova  <- anova(bd_study)
cat("\nbetadisper ANOVA (homogeneity of dispersions by study):\n")
print(bd_anova)

bd_disease  <- betadisper(ait_dist, group = meta_perm$disease_clean)
bd_anova_d  <- anova(bd_disease)
cat("\nbetadisper ANOVA (homogeneity of dispersions by disease):\n")
print(bd_anova_d)

cat("--- PCoA axes ~ study/disease ANOVA ---\n")

pc_anova_results <- lapply(c("PC1", "PC2"), function(pc) {
  coords <- data.frame(
    value      = pcoa_clr$points[, which(c("PC1", "PC2") == pc)],
    study_name = meta[rownames(pcoa_clr$points), "study_name"],
    disease    = meta[rownames(pcoa_clr$points), "disease_clean"]
  )
  
  fit_study     <- summary(aov(value ~ study_name, data = coords))
  r2_study_ax   <- fit_study[[1]]["study_name", "Sum Sq"] / sum(fit_study[[1]][, "Sum Sq"])
  p_study_ax    <- fit_study[[1]]["study_name", "Pr(>F)"]
  
  fit_disease   <- summary(aov(value ~ disease, data = coords))
  r2_disease_ax <- fit_disease[[1]]["disease", "Sum Sq"] / sum(fit_disease[[1]][, "Sum Sq"])
  p_disease_ax  <- fit_disease[[1]]["disease", "Pr(>F)"]
  
  data.frame(axis = pc, var_pct = var_explained_clr[which(c("PC1", "PC2") == pc)],
             r2_study = round(r2_study_ax, 3), p_study = round(p_study_ax, 4),
             r2_disease = round(r2_disease_ax, 3), p_disease = round(p_disease_ax, 4))
})

pc_anova_df <- do.call(rbind, pc_anova_results)
cat("\nVariance in PCoA axes explained by study_name vs disease_clean:\n")
print(pc_anova_df)

write.csv(pc_anova_df, file.path(output_dir, "02_pcoa_axes_anova.csv"), row.names = FALSE)

pc_anova_long <- pc_anova_df |>
  select(axis, r2_study, r2_disease) |>
  tidyr::pivot_longer(cols = c(r2_study, r2_disease), names_to = "factor", values_to = "R2") |>
  mutate(factor = recode(factor, "r2_study" = "Study (batch)", "r2_disease" = "Disease (biology)"),
         axis_label = paste0(axis, "\n(", pc_anova_df$var_pct[match(axis, pc_anova_df$axis)], "%)"))

p_anova_bar <- ggplot(pc_anova_long, aes(x = axis_label, y = R2, fill = factor)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.6) +
  scale_fill_manual(values = c("Study (batch)" = "#E84855", "Disease (biology)" = "#3A86FF"),
                    name = "Source of variance") +
  scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
  geom_hline(yintercept = 0.15, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  annotate("text", x = 0.6, y = 0.16, label = "15% threshold", size = 3, color = "grey40", hjust = 0) +
  labs(title = "S2.5 - Variance in PCoA axes explained by study vs disease",
       subtitle = "Aitchison distance (CLR) | ANOVA R2 per axis | dashed = 15% batch concern threshold",
       x = "PCoA axis (% variance explained by axis)", y = "R2 (fraction of axis variance)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

print(p_anova_bar)
ggsave(file.path(figures_dir, "S2.5b_pcoa_axes_anova.png"), p_anova_bar, width = 8, height = 5, dpi = 300)
cat("[S2.5] Figures saved.\n\n")

cat("--- BATCH EFFECT DECISION ---\n")
cat(sprintf("R2 study_name (PERMANOVA) = %.1f%%\n", r2_study * 100))

if (r2_study > 0.15 & p_study < 0.05) {
  cat(">> HIGH batch effect detected (R2 > 15%, p < 0.05)\n")
  cat(">> RECOMMENDATION: apply MMUPHin batch correction (see S2.7)\n")
  batch_correction_needed <- TRUE
} else if (r2_study > 0.08 & p_study < 0.05) {
  cat(">> MODERATE batch effect detected (R2 8-15%, p < 0.05)\n")
  cat(">> RECOMMENDATION: correction still run in S2.7 for comparison, but LODO remains primary safeguard\n")
  batch_correction_needed <- FALSE
} else {
  cat(">> LOW batch effect (R2 < 8% or p >= 0.05)\n")
  cat(">> RECOMMENDATION: correction still run in S2.7 for comparison, but likely not needed for ML\n")
  batch_correction_needed <- FALSE
}

cat(sprintf("\nbatch_correction_needed = %s\n\n", batch_correction_needed))


# =============================================================================
# S2.6 - POST-ASSESSMENT PCoA VISUALISATIONS (no correction, for reference)
# =============================================================================
# These are genuinely different views (disease ellipses; faceted case/control
# by study; faceted case/control by disease) - not duplicates of S2.5.

cat("=== S2.6: Post-assessment PCoA visualisations ===\n")

hull_disease <- do.call(rbind, lapply(split(pcoa_clr_df, pcoa_clr_df$disease), function(df) {
  df[chull(df$PC1, df$PC2), ]
}))

p_pcoa_disease_ellipses <- ggplot(pcoa_clr_df, aes(x = PC1, y = PC2, color = disease_group)) +
  geom_point(alpha = 0.65, size = 1.6) +
  stat_ellipse(aes(fill = disease_group), geom = "polygon", alpha = 0.08,
               level = 0.95, type = "t", color = NA) +
  stat_ellipse(level = 0.95, type = "t", linewidth = 0.6, linetype = "dashed") +
  scale_color_manual(values = disease_colors, name = "Disease group") +
  scale_fill_manual(values = disease_colors, guide = "none") +
  annotate("text", x = Inf, y = Inf,
           label = sprintf("PERMANOVA\nR2(disease) = %.1f%%, p = %.4f\nR2(study) = %.1f%%, p = %.4f",
                           r2_disease * 100, perm_result["disease_clean", "Pr(>F)"],
                           r2_study * 100, p_study),
           hjust = 1.05, vjust = 1.4, size = 3.2, color = "grey30") +
  labs(title = "S2.6 - PCoA - Aitchison distance (CLR, post-filtering, before correction)",
       subtitle = "Coloured by disease group | 95% confidence ellipses",
       x = sprintf("PC1 (%.1f%%)", var_explained_clr[1]),
       y = sprintf("PC2 (%.1f%%)", var_explained_clr[2])) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right")

print(p_pcoa_disease_ellipses)
ggsave(file.path(figures_dir, "S2.6a_PCoA_disease_ellipses.png"),
       p_pcoa_disease_ellipses, width = 9, height = 6, dpi = 300)


cat("[S2.6a/b] Saved.\n\n")

cat("=== S2.6c/d: Faceted PCoA - Case vs Control, by study then by disease ===\n")

cc_colors <- c("Case" = "#2E86AB", "Control" = "#A8DADC")

p_facet_study_cc <- ggplot(pcoa_clr_df, aes(x = PC1, y = PC2, color = case_control)) +
  geom_point(alpha = 0.7, size = 1.3) +
  stat_ellipse(aes(fill = case_control), geom = "polygon", alpha = 0.10,
               level = 0.95, type = "t", color = NA) +
  stat_ellipse(level = 0.95, type = "t", linewidth = 0.5, linetype = "dashed") +
  scale_color_manual(values = cc_colors, name = NULL) +
  scale_fill_manual(values = cc_colors, guide = "none") +
  facet_wrap(~ study_name, ncol = 4, scales = "fixed") +
  labs(title = "S2.6c - PCoA (Aitchison, CLR) - Case vs Control, one panel per study",
       subtitle = "95% confidence ellipses | same PC1/PC2 scale across all panels",
       x = sprintf("PC1 (%.1f%%)", var_explained_clr[1]),
       y = sprintf("PC2 (%.1f%%)", var_explained_clr[2])) +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 9),
        legend.position = "bottom")

print(p_facet_study_cc)
ggsave(file.path(figures_dir, "S2.6c_PCoA_facet_by_study_CaseControl.png"),
       p_facet_study_cc, width = 13, height = 8, dpi = 300)

p_facet_disease_cc <- ggplot(pcoa_clr_df, aes(x = PC1, y = PC2, color = case_control)) +
  geom_point(alpha = 0.7, size = 1.4) +
  stat_ellipse(aes(fill = case_control), geom = "polygon", alpha = 0.10,
               level = 0.95, type = "t", color = NA) +
  stat_ellipse(level = 0.95, type = "t", linewidth = 0.6, linetype = "dashed") +
  scale_color_manual(values = cc_colors, name = NULL) +
  scale_fill_manual(values = cc_colors, guide = "none") +
  facet_wrap(~ disease_group, ncol = 3, scales = "fixed") +
  labs(title = "S2.6d - PCoA (Aitchison, CLR) - Case vs Control, one panel per disease",
       subtitle = "95% confidence ellipses | cohorts pooled within each disease group",
       x = sprintf("PC1 (%.1f%%)", var_explained_clr[1]),
       y = sprintf("PC2 (%.1f%%)", var_explained_clr[2])) +
  theme_bw(base_size = 12) +
  theme(strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 10),
        legend.position = "bottom")

print(p_facet_disease_cc)
ggsave(file.path(figures_dir, "S2.6d_PCoA_facet_by_disease_CaseControl.png"),
       p_facet_disease_cc, width = 11, height = 4.5, dpi = 300)
cat("[S2.6c/d] Saved.\n\n")

# =============================================================================
# S2.7 SAVE OUTPUTS (main pipeline, unchanged)
# =============================================================================

cat("=== SAVING OUTPUTS ===\n")

saveRDS(abund_filtered, file.path(output_dir, "02_abund_filtered.rds"))
saveRDS(abund_clr, file.path(output_dir, "02_abund_clr.rds"))
saveRDS(meta, file.path(output_dir, "02_meta_clean.rds"))

write.csv(taxon_stats, file.path(output_dir, "02_taxon_stats.csv"), row.names = FALSE)

perm_table <- as.data.frame(perm_result)
perm_table$term <- rownames(perm_table)
write.csv(perm_table, file.path(output_dir, "02_permanova_results.csv"), row.names = FALSE)

saveRDS(batch_correction_needed, file.path(output_dir, "02_batch_correction_needed.rds"))

cat("\nFiles saved to", output_dir, ":\n")
cat("  02_abund_filtered.rds           - filtered relative abundance (rarefaction branch)\n")
cat("  02_abund_clr.rds                - CLR-transformed matrix (ML branch, pre-correction)\n")
cat("  02_meta_clean.rds               - cleaned metadata\n")
cat("  02_taxon_stats.csv              - prevalence/abundance stats per taxon\n")
cat("  02_permanova_results.csv        - PERMANOVA output table (before correction)\n")
cat("  02_batch_correction_needed.rds  - batch decision flag (documentation only, see S2.5)\n")

cat("\nFigures saved to", figures_dir, ":\n")
cat("  A1_cohort_overview / A2_geographic / A3_cases_vs_controls\n")
cat("  S2.1b_prevalence_vs_abundance_by_disease.png\n")
cat("  S2.1c_abundance_distribution.png\n")
cat("  S2.1d_sample_abundance_sum.png\n")
cat("  S2.1f_heatmap_markers_presence.png\n")
cat("  S2.1g_heatmap_markers_abundance.png\n")
cat("  S2.1h_intra_inter_study_distance.png\n")
cat("  S2.2_PCoA_prefilter_study.png\n")
cat("  S2.5a_PCoA_by_study.png / S2.5b_pcoa_axes_anova.png\n")
cat("  S2.6a-d_PCoA (disease ellipses, combined panel, faceted case/control)\n")
s
cat("  data/02_abund_corrected.rds / 02_abund_clr_corrected.rds\n")
cat("  data/02_pcoa_corrected_df.rds / 02_permanova_corrected.csv\n")
cat("  data/02_abund_clr_corrected.parquet\n")

cat("\nProceed to Script 3 (rarefaction + diversity) - continue using\n")
cat("02_abund_filtered.rds as before (ML pipeline unchanged, LODO + per-fold CLR).\n")
cat("Batch-corrected data (post_batch_corr/) is for comparison/discussion only,\n")
cat("to be integrated into the ML pipeline only if validated with Fred.\n\n")
