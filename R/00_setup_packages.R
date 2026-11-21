# R/00_setup_packages.R
# =============================================================================
# Package loader for the mammary_geneset_library project.
#
# Sourced once at session start, and again at the top of every numbered
# script (the re-source is cheap when packages are already attached).
# Single source of truth for package dependencies and project-wide
# constants (version, results dir).
# =============================================================================

options(stringsAsFactors = FALSE)

# --- Core tidyverse + IO ---
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(readxl)
  library(stringr)
  library(purrr)
  library(tibble)
})

# --- MSigDB + fGSEA + AnnotationDbi ---
suppressPackageStartupMessages({
  library(msigdbr)
  library(fgsea)
  library(org.Mm.eg.db)
  library(org.Hs.eg.db)
})

# --- MitoCarta cSplit helper ---
suppressPackageStartupMessages({
  library(splitstackshape)
})

# --- TF regulon sources (used by 07_build_tf_target_sets.R) ---
# dorothea ships the curated mouse regulon (dorothea_mm, confidence A-E);
# decoupleR is its successor query layer. ChIP-Atlas target tables are pulled
# over HTTP by 07 (no package). MSigDB C3:TFT comes via msigdbr (already loaded).
suppressPackageStartupMessages({
  library(dorothea)
  library(decoupleR)
})

# --- biomaRt is loaded ONLY if the cached ortholog table is absent.
# The cached table at data/raw/from_myc_mouse/ortholog_table.rds is the
# project's reproducibility anchor; never silently rebuilt at runtime.
# Sandbox-only cross-check libraries (babelgene, orthogene) are NOT
# attached here — they are pulled in via requireNamespace() inside the
# if (FALSE) sandbox block of R/03_ortholog_utilities.R.

# --- Project-wide constants ---
MGSL_VERSION      <- "v1"
MGSL_RESULTS_DIR  <- here::here("results")

MGSL_OUTPUTS_DIR  <- here::here("outputs")
MGSL_QC_DIR       <- here::here("outputs", "qc")

# Ensure results / outputs directories exist (cheap if already present).
dir.create(MGSL_RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(MGSL_QC_DIR,      recursive = TRUE, showWarnings = FALSE)

message("mammary_geneset_library ", MGSL_VERSION,
        " — packages loaded, results dir: ", MGSL_RESULTS_DIR)
