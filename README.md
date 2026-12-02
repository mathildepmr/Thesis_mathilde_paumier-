# Thesis_mathilde_paumier

A reproducible machine-learning pipeline for evaluating cross-disease generalisation of gut microbiome signatures across colorectal cancer, type 2 diabetes, and atherosclerotic cardiovascular disease using Leave-One-Disease-Out validation.


<img width="1536" height="1024" alt="LOGO_thèse" src="https://github.com/user-attachments/assets/01345a53-f9a8-4664-af58-372f9bd14925" />


MSc Applied Bioinformatics thesis, Cranfield University (2025-26)
Author: Mathilde Paumier
Supervisors: Prof. Frederic Coulon, Dr Maria Anastasiadi

This repository contains the R code used to test whether gut microbiome-based machine learning models trained on several non-communicable diseases (NCDs) can predict a disease category that was entirely absent from training.

## Overview

Colorectal cancer (CRC), type 2 diabetes (T2D) and atherosclerotic cardiovascular disease (ACVD) share metabolic and inflammatory mechanisms, but microbiome-based diagnostics are mostly disease-specific. This project uses a **Leave-One-Disease-Out (LODO)** framework: models are trained on two diseases plus their controls and tested on the held-out disease versus its controls (binary Case/Control, metric = AUROC).

**Dataset.** 1,742 shotgun metagenomes (905 cases, 837 controls) from 8 cohorts of [curatedMetagenomicData](https://bioconductor.org/packages/curatedMetagenomicData/):

| Disease | Cohorts |
|---|---|
| CRC | YachidaS_2019, WirbelJ_2018, ZellerG_2014, VogtmannE_2016, YuJ_2015 |
| T2D | QinJ_2012, KarlssonFH_2013 |
| ACVD | JieZ_2017 |

**Models.** Random Forest (ranger), Elastic Net (SIAMCAT) and SVM-RBF (e1071), each run under three data-preparation scenarios:

| Scenario | Description |
|---|---|
| `no_covar` | Microbial CLR features only |
| `covar` | + age, gender, BMI (primary inductive analysis) |
| `covar_batch` | + covariates + per-study mean-centering in CLR space (transductive sensitivity analysis) |

## Main findings

- Cross-disease AUROC ranged from **0.582 to 0.805**, above chance in nearly every held-out disease/scenario combination.
- Performance was disease-dependent: lowest for CRC, highest for ACVD. The ACVD result is confounded with study of origin (single cohort) and should be read as an upper bound.
- *Roseburia intestinalis* was significantly depleted in all three diseases (model-independent signal, with a depleted functional footprint in ACVD and T2D).
- *Streptococcus salivarius* was a robust cross-model feature but with disease-dependent direction (depleted in CRC/T2D, enriched in ACVD).
- Per-study centering did not consistently improve cross-disease performance.

Full details, limitations and discussion are in the thesis report.

## Pipeline

The analysis is organised as six sequential R scripts:

| Script | Purpose |
|---|---|
| `[01_...R]` | Data acquisition from curatedMetagenomicData and merging of the 8 cohorts |
| `[02_...R]` | QC, prevalence/abundance filtering (2% / 1e-4), CLR transformation, batch-effect assessment (PCoA, PERMANOVA, betadisper) |
| `[03_...R]` | ML preparation: feature matrix, labels, metadata, LODO folds |
| `[04_...R]` | LODO training (RF, SVM-RBF, Elastic Net) x 3 scenarios, AUROC and confusion matrices, feature consistency, top-N sensitivity analysis |
| `[05_...R]` | Post-hoc analysis: DeLong tests, RF/EN direction agreement, Wilcoxon + BH-FDR, Cliff's delta, HUMAnN pathway analysis |
| `[06_...R]` | Synthesis tables and figures, draft results narrative |

Run the scripts in numerical order. Each script reads the outputs of the previous one from `data/processed/`.

## Repository structure

```
.
├── scripts/                 # Scripts 1-6 [adapt to your folder names]
├── data/
│   └── processed/           # Intermediate and final tables (01_*, 02_*, ... 06_*)
├── models/                  # Fitted models per scenario and fold (04_*)
├── figures/
│   ├── QC/                  # Script 2 figures
│   ├── ML/                  # Script 4 figures
│   └── downstream/          # Script 6 figures
├── renv.lock                # Package versions
└── README.md
```

## Requirements

- R 4.5.1
- CRAN: dplyr, tidyr, stringr, ggplot2, patchwork, vegan, ranger, e1071, pROC, caret, effsize, compositions, ggrepel, arrow, among others
- Bioconductor: curatedMetagenomicData (3.18.0), SummarizedExperiment, SIAMCAT (2.14.0)

Full package versions are listed in Supplementary Table S5 of the thesis and captured in `renv.lock`.

```r
install.packages("renv")
renv::restore()
```

## Data

No raw data is included. Profiles are retrieved from curatedMetagenomicData (Bioconductor release 3.22, snapshot 2025-10-07). Species-level taxonomic profiles (MetaPhlAn) and MetaCyc pathway abundances (HUMAnN 3.0) are both pre-computed in that resource, so HUMAnN was not run on raw reads.

## Methodological notes

- CLR is computed with a sample-specific pseudocount (half the smallest non-zero value) and applied **inside each LODO fold**.
- Taxonomic filtering was applied once on all samples using unsupervised statistics only (no label leakage, but mild preprocessing leakage across folds; see Limitations in the thesis).
- Disease and study of origin are structurally confounded: each LODO fold tests generalisation to an unseen disease and unseen cohorts simultaneously.
- Per-study centering (`covar_batch`) uses unlabelled test-partition features to estimate held-out study means, so it is transductive.
- Random seed: 42.

## Ethics

Approved by the Cranfield University Research Ethics System (CURES/28123/2026). Only publicly available, previously published data were used.

## Citation

> Paumier, M. (2026). *Integrative Machine Learning of the Gut Microbiome for Cross-Disease Prediction and Shared Biomarker Discovery in Non-Communicable Diseases*. MSc thesis, Cranfield University.

This work has not been published in a peer-reviewed journal.

## Acknowledgements

Supervised by Prof. Frederic Coulon and Dr Maria Anastasiadi (Cranfield University). AI tools were used for coding assistance, language editing and grammar checking, in accordance with Cranfield University's guidelines on the responsible use of AI.

