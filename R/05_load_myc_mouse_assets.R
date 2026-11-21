# R/05_load_myc_mouse_assets.R
# =============================================================================
# Critical reuse layer: pull the MYC-only subset of the snapshot
# gene_sets_list.rds, re-orthologate the Felsher GMX as a cross-check,
# load the 15 Tang cell-death CSVs, and build CDC_* stratifications
# from cell_death_genes_consolidated.rds.
#
# Note on Tang CSVs: data/raw/from_myc_mouse/README.md describes them as
# "Originally human, mouse-converted via ortholog_table" but inspection
# of the file content shows the gene column still holds HUMAN symbols
# (uppercase, with ENSG human Ensembl IDs in gene_id). The CSV content
# is the source of truth, so this script ortholog-maps them via
# human_to_mouse() rather than trusting the README claim.
#
# Outputs:
#   results/myc_signature_sets.rds      + _provenance
#   results/tang_cell_death_sets.rds    + _provenance
#   results/cdc_sets.rds                + _provenance
# =============================================================================

source(here::here("R", "00_setup_packages.R"))
source(here::here("R", "03_ortholog_utilities.R"))

snap_dir <- here::here("data", "raw", "from_myc_mouse")

# =============================================================================
# 1. MYC subset of snapshot gene_sets_list.rds
# =============================================================================

gsl_path <- file.path(snap_dir, "gene_sets_list.rds")
if (!file.exists(gsl_path)) stop("Snapshot gene_sets_list.rds missing: ", gsl_path)

gene_sets_list <- readRDS(gsl_path)

myc_names <- grep("^MYC_", names(gene_sets_list), value = TRUE)
if (length(myc_names) == 0) {
  stop("No MYC_* entries found in snapshot gene_sets_list.rds")
}

myc_signature_sets <- gene_sets_list[myc_names]
myc_signature_sets <- lapply(myc_signature_sets, function(g) sort(unique(g)))

# Felsher integrative must be present and non-empty
felsher_key <- "MYC_felsher_integrative_signature"
if (!felsher_key %in% names(myc_signature_sets)) {
  stop("Snapshot missing the integrative Felsher signature: ", felsher_key)
}
if (length(myc_signature_sets[[felsher_key]]) == 0) {
  stop("Snapshot Felsher integrative signature is empty")
}
message(sprintf("MYC subset: %d sets extracted (Felsher integrative = %d genes)",
                length(myc_signature_sets),
                length(myc_signature_sets[[felsher_key]])))

# Cross-check vs re-orthologated Felsher GMX
# -----------------------------------------------------------------------------
# The snapshot's MYC_* sets were built in 01_load_data.R via deframe() +
# named-vector lookup, which silently picks ONE mouse paralog per human
# gene. Our re-orthologation expands one-to-many, so re-mapped sets are
# expected to be EQUAL or LARGER. Drift in the other direction (smaller
# re-mapped set) would indicate a real problem.

gmx_path <- file.path(snap_dir, "myc_signature_genesets.gmx")
if (file.exists(gmx_path)) {
  gmx_table <- utils::read.delim(
    gmx_path,
    header           = FALSE,
    sep              = "\t",
    fill             = TRUE,
    stringsAsFactors = FALSE
  )
  # Column-oriented: row 1 = set name, row 2 = description, rows 3+ = genes
  gmx_sets <- apply(gmx_table, 2, function(col) {
    col <- col[!is.na(col) & col != ""]
    if (length(col) <= 2) return(character(0))
    col[-(1:2)]
  })
  names(gmx_sets) <- as.character(gmx_table[1, ])
  gmx_sets <- gmx_sets[nzchar(names(gmx_sets))]

  drift_report <- purrr::imap_dfr(gmx_sets, function(human_genes, gmx_name) {
    if (length(human_genes) == 0) return(NULL)
    mapped <- human_to_mouse(
      human_genes,
      set_name = paste0("MYC_GMX_CROSSCHECK_", toupper(gmx_name))
    )
    mouse_set <- unique(mapped$mouse_symbol)

    snapshot_name <- paste0("MYC_", gmx_name)
    n_snap <- if (snapshot_name %in% names(myc_signature_sets)) {
      length(myc_signature_sets[[snapshot_name]])
    } else NA_integer_

    tibble::tibble(
      gmx_name       = gmx_name,
      snapshot_name  = snapshot_name,
      n_snapshot     = n_snap,
      n_remapped     = length(mouse_set),
      n_gained       = length(mouse_set) - dplyr::coalesce(n_snap, 0L)
    )
  })
  message("MYC GMX cross-check (expect re-mapped >= snapshot when one-to-many expansion adds paralogs):")
  print(drift_report)

  # Flag unexpected shrinkage (re-mapped < snapshot)
  shrinkers <- drift_report %>%
    dplyr::filter(!is.na(n_snapshot), n_remapped < n_snapshot)
  if (nrow(shrinkers) > 0) {
    warning("MYC GMX re-map shrunk vs snapshot — investigate:\n",
            paste(capture.output(print(shrinkers)), collapse = "\n"))
  }
} else {
  message("MYC GMX file not found at ", gmx_path,
          " — skipping cross-check (snapshot sets used as-is)")
}

# Provenance
myc_signature_provenance <- tibble::tibble(
  set_name         = names(myc_signature_sets),
  source           = ifelse(names(myc_signature_sets) == felsher_key,
                            "Felsher integrative signature (myc_mouse snapshot)",
                            "Felsher MYC compendium GMX (myc_mouse snapshot)"),
  tier             = "primary",
  category_primary = "MYC_signatures",
  category         = ifelse(names(myc_signature_sets) == felsher_key,
                            "Felsher integrative",
                            "Felsher compendium"),
  size_mouse       = lengths(myc_signature_sets),
  notes            = "Extracted verbatim from data/raw/from_myc_mouse/gene_sets_list.rds; snapshot used deframe() lookup so paralog coverage may be partial — see drift report in console"
)

saveRDS(myc_signature_sets,       here::here("results", "myc_signature_sets.rds"))
saveRDS(myc_signature_provenance, here::here("results", "myc_signature_sets_provenance.rds"))

# =============================================================================
# 2. Tang cell death modalities
# =============================================================================

tang_dir <- file.path(snap_dir, "cell-death")
.tang_hint <- paste0(
  "\nThe 15 RCDdb cell-death CSVs are not distributed with this repository. ",
  "data/raw/README.md says where to obtain them; check them with ",
  "`Rscript data/check_inputs.R`.")
if (!dir.exists(tang_dir)) stop("Tang cell-death directory missing: ", tang_dir,
                                .tang_hint)

tang_files <- list.files(tang_dir, pattern = "\\.csv$", full.names = TRUE)
if (length(tang_files) == 0) stop("No Tang CSVs found in ", tang_dir, .tang_hint)

# Verify expected columns on the first file
first_cols <- colnames(readr::read_csv(tang_files[1], n_max = 0, show_col_types = FALSE))
if (!"gene" %in% first_cols) {
  stop("Tang CSV ", basename(tang_files[1]), " missing 'gene' column (saw: ",
       paste(first_cols, collapse = ", "), ")")
}

tang_modality_name <- function(file_stem) {
  paste0("TANG_",
         toupper(stringr::str_replace_all(file_stem, "[^A-Za-z0-9]+", "_")))
}

tang_cell_death_sets <- purrr::map(tang_files, function(f) {
  df <- readr::read_csv(f, show_col_types = FALSE)
  human_syms <- unique(stats::na.omit(as.character(df$gene)))
  human_syms <- human_syms[human_syms != ""]
  if (length(human_syms) == 0) return(character(0))

  set_name <- tang_modality_name(tools::file_path_sans_ext(basename(f)))
  mapped   <- human_to_mouse(human_syms, set_name = set_name)
  sort(unique(mapped$mouse_symbol))
}) %>%
  stats::setNames(vapply(
    tang_files,
    function(f) tang_modality_name(tools::file_path_sans_ext(basename(f))),
    character(1)
  ))

# Provenance: TANG_APOPTOSIS Category = "Apoptosis"; others = modality name
tang_modality_category <- function(name) {
  # Strip TANG_ prefix and convert underscores back to spaces, Title Case
  bare <- sub("^TANG_", "", name)
  bare <- stringr::str_replace_all(bare, "_", " ")
  stringr::str_to_title(bare)
}

tang_provenance <- tibble::tibble(
  set_name         = names(tang_cell_death_sets),
  source           = "Tang et al. 2024 (doi:10.1016/j.csbj.2024.08.012) cell death modalities",
  tier             = "primary",
  category_primary = "Apoptosis",
  category         = vapply(names(tang_cell_death_sets),
                            tang_modality_category, character(1)),
  size_mouse       = lengths(tang_cell_death_sets),
  notes            = "Original CSVs hold human symbols (contra snapshot README); mapped to mouse via 03_ortholog_utilities::human_to_mouse"
)

saveRDS(tang_cell_death_sets, here::here("results", "tang_cell_death_sets.rds"))
saveRDS(tang_provenance,      here::here("results", "tang_cell_death_sets_provenance.rds"))

message(sprintf("Tang: %d modality sets built from %d CSVs",
                length(tang_cell_death_sets), length(tang_files)))

# =============================================================================
# 3. CDC sets from cell_death_genes_consolidated.rds
# =============================================================================
# Stratification: effect x pathway, with an optional _MITO suffix for the
# is_mitochondrial == TRUE subset. is_core flag is captured in provenance
# but does NOT spawn separate sets (only 57 core genes total). Sets with
# fewer than 5 genes are dropped. Ambiguous/unclassified effect rows are
# not emitted in v1.

cdc_path <- file.path(snap_dir, "cell_death_genes_consolidated.rds")
if (!file.exists(cdc_path)) stop("CDC file missing: ", cdc_path)

cdc <- readRDS(cdc_path) %>%
  tibble::as_tibble() %>%
  dplyr::filter(
    !is.na(mouse_symbol),
    mouse_symbol != "",
    effect %in% c("pro-death", "pro-survival"),
    pathway %in% c("apoptosis", "CICD", "both")
  )

# pathway == "both" maps to BOTH apoptosis and CICD strata (one row each)
cdc_long <- dplyr::bind_rows(
  cdc %>% dplyr::filter(pathway == "apoptosis") %>%
    dplyr::mutate(pathway_norm = "APOPTOSIS"),
  cdc %>% dplyr::filter(pathway == "CICD") %>%
    dplyr::mutate(pathway_norm = "CICD"),
  cdc %>% dplyr::filter(pathway == "both") %>%
    dplyr::mutate(pathway_norm = "APOPTOSIS"),
  cdc %>% dplyr::filter(pathway == "both") %>%
    dplyr::mutate(pathway_norm = "CICD")
) %>%
  dplyr::mutate(
    effect_norm = dplyr::case_when(
      effect == "pro-death"    ~ "PRODEATH",
      effect == "pro-survival" ~ "PROSURVIVAL"
    )
  )

# Build the 8 combinations: 2 effects x 2 pathways x {all, _MITO}
cdc_combos <- tidyr::expand_grid(
  effect_norm  = c("PRODEATH", "PROSURVIVAL"),
  pathway_norm = c("APOPTOSIS", "CICD"),
  mito_suffix  = c("", "_MITO")
)

cdc_sets <- purrr::pmap(cdc_combos, function(effect_norm, pathway_norm, mito_suffix) {
  subset_df <- cdc_long %>%
    dplyr::filter(effect_norm == !!effect_norm,
                  pathway_norm == !!pathway_norm)
  if (mito_suffix == "_MITO") {
    subset_df <- subset_df %>% dplyr::filter(is_mitochondrial)
  }
  sort(unique(subset_df$mouse_symbol))
})
names(cdc_sets) <- with(
  cdc_combos,
  paste0("CDC_", effect_norm, "_", pathway_norm, mito_suffix)
)

# Drop sets with size < 5 (per plan)
keep <- lengths(cdc_sets) >= 5
dropped <- names(cdc_sets)[!keep]
if (length(dropped) > 0) {
  message("CDC: dropping ", length(dropped), " set(s) with size < 5: ",
          paste(dropped, collapse = ", "))
}
cdc_sets <- cdc_sets[keep]

cdc_provenance <- tibble::tibble(
  set_name         = names(cdc_sets),
  source           = "cell_death_genes_consolidated.rds (myc_mouse snapshot)",
  tier             = "primary",
  category_primary = "Apoptosis",
  category         = dplyr::case_when(
    grepl("_APOPTOSIS",    names(cdc_sets)) ~ "Consolidated apoptosis",
    grepl("_CICD",         names(cdc_sets)) ~ "CICD",
    TRUE                                    ~ "Consolidated cell death"
  ),
  size_mouse       = lengths(cdc_sets),
  notes            = "Pre-mapped via MyGene.info + HomoloGene (~93% in source); not re-routed through human_to_mouse(). is_core flag dropped from stratification (only 57 core genes total)."
)

saveRDS(cdc_sets,        here::here("results", "cdc_sets.rds"))
saveRDS(cdc_provenance,  here::here("results", "cdc_sets_provenance.rds"))

message(sprintf("CDC: %d set(s) emitted (%d combos requested, %d dropped at size<5)",
                length(cdc_sets), nrow(cdc_combos), length(dropped)))

message(sprintf(
  "myc_mouse asset reuse complete: %d MYC sets, %d Tang sets, %d CDC sets",
  length(myc_signature_sets), length(tang_cell_death_sets), length(cdc_sets)
))

# === interactive sanity checks (not executed by Rscript / source()) ===
if (FALSE) {
  myc  <- readRDS(here::here("results", "myc_signature_sets.rds"))
  tang <- readRDS(here::here("results", "tang_cell_death_sets.rds"))
  cdc  <- readRDS(here::here("results", "cdc_sets.rds"))

  sort(lengths(myc),  decreasing = TRUE) %>% print()
  sort(lengths(tang), decreasing = TRUE) %>% print()
  sort(lengths(cdc),  decreasing = TRUE) %>% print()

  # Felsher integrative present?
  stopifnot("MYC_felsher_integrative_signature" %in% names(myc))

  # Curiosity probe — overlap between Felsher MYC integrative and TANG Apoptosis
  length(intersect(myc$MYC_felsher_integrative_signature,
                   tang$TANG_APOPTOSIS))

  # Provenance combined
  prov <- dplyr::bind_rows(
    readRDS(here::here("results", "myc_signature_sets_provenance.rds")),
    readRDS(here::here("results", "tang_cell_death_sets_provenance.rds")),
    readRDS(here::here("results", "cdc_sets_provenance.rds"))
  )
  dplyr::count(prov, category_primary, category) %>% print(n = Inf)
}
