# R/01_pull_msigdb.R
# =============================================================================
# Pull mouse MSigDB collections used downstream by builders 06, 09, 10, 11.
#
# Saves:
#   results/msigdb_sets.rds      — long tibble (gs_name, gs_collection,
#                                  gs_subcollection, mouse_symbol)
#   results/msigdb_sets_list.rds — named list (name -> char vector)
#
# Downstream builders subset and re-prefix names; this script does NOT
# assign Category_Primary labels.
# =============================================================================

source(here::here("R", "00_setup_packages.R"))

# msigdbr column-name compatibility shim
# -----------------------------------------------------------------------------
# Older msigdbr (< 10.0) uses gs_cat / gs_subcat. Newer (>= 10.0) uses
# gs_collection / gs_subcollection. Both styles surface gs_name and
# (mouse_symbol or gene_symbol). Normalise to a stable internal schema.
normalise_msigdbr <- function(df) {
  cn <- colnames(df)
  collection_col    <- intersect(c("gs_collection", "gs_cat"), cn)[1]
  subcollection_col <- intersect(c("gs_subcollection", "gs_subcat"), cn)[1]
  symbol_col        <- intersect(c("gene_symbol", "mouse_symbol"), cn)[1]
  if (is.na(symbol_col)) stop("msigdbr: neither gene_symbol nor mouse_symbol present")
  out <- df %>%
    dplyr::transmute(
      gs_name           = gs_name,
      gs_collection     = if (!is.na(collection_col))    .data[[collection_col]]    else NA_character_,
      gs_subcollection  = if (!is.na(subcollection_col)) .data[[subcollection_col]] else NA_character_,
      mouse_symbol      = .data[[symbol_col]]
    )
  out
}

# Pull collections
# -----------------------------------------------------------------------------
# Pull whole categories rather than filtering by subcategory at the API
# level — subcategory names have shifted across MSigDB releases (notably
# KEGG -> KEGG_LEGACY + KEGG_MEDICUS in 2024.1+). Filtering in R afterwards
# is robust to those renames.
message("Pulling MSigDB collections for Mus musculus ...")

hallmark_raw <- msigdbr::msigdbr(species = "Mus musculus", category = "H")
c2_raw       <- msigdbr::msigdbr(species = "Mus musculus", category = "C2")
c3_raw       <- msigdbr::msigdbr(species = "Mus musculus", category = "C3")
c5_raw       <- msigdbr::msigdbr(species = "Mus musculus", category = "C5")

hallmark <- normalise_msigdbr(hallmark_raw)
c2       <- normalise_msigdbr(c2_raw)
c3       <- normalise_msigdbr(c3_raw)
c5       <- normalise_msigdbr(c5_raw)

message(sprintf("  Hallmark : %d rows, %d unique sets",
                nrow(hallmark), dplyr::n_distinct(hallmark$gs_name)))
message(sprintf("  C2       : %d rows, %d unique sets",
                nrow(c2), dplyr::n_distinct(c2$gs_name)))
message(sprintf("  C3       : %d rows, %d unique sets",
                nrow(c3), dplyr::n_distinct(c3$gs_name)))
message(sprintf("  C5       : %d rows, %d unique sets",
                nrow(c5), dplyr::n_distinct(c5$gs_name)))

# Subset C2: CP (REACTOME, KEGG_*, WIKIPATHWAYS) and CGP (MYC + mammary/breast)
# -----------------------------------------------------------------------------
c2_cp <- c2 %>%
  dplyr::filter(stringr::str_starts(gs_subcollection, "CP:"))

c2_cgp_mamm_myc_pattern <- paste(
  "MYC",
  "MAMMA",
  "BREAST",
  "ERBB2",
  "STEIN_",
  "CHARAFE_",
  "LANDIS_",
  "DANG_",
  "SCHUHMACHER_",
  "COLLER_",
  "KIM_MYC",
  "ZELLER_",
  sep = "|"
)
c2_cgp <- c2 %>%
  dplyr::filter(gs_subcollection == "CGP") %>%
  dplyr::filter(stringr::str_detect(gs_name, c2_cgp_mamm_myc_pattern))

# Subset C3: TFT for MYC / NRF1 / GABPA / ESRRA
c3_tf_pattern <- "(^|_)(MYC|NRF1|GABPA|ESRRA)($|_)"
c3_tft <- c3 %>%
  dplyr::filter(stringr::str_starts(gs_subcollection, "TFT")) %>%
  dplyr::filter(stringr::str_detect(gs_name, c3_tf_pattern))

# Subset C5: GO:BP terms for mammary / branching / hormone / lactation
c5_term_pattern <- paste(
  "MAMMARY",
  "BRANCHING",
  "LACTATION",
  "HORMONE_RESPONSE",
  "MORPHOGENESIS_OF_A_BRANCHING_EPITHELIUM",
  sep = "|"
)
c5_gobp <- c5 %>%
  dplyr::filter(stringr::str_detect(gs_subcollection, "GO:BP|BP")) %>%
  dplyr::filter(stringr::str_detect(gs_name, c5_term_pattern))

message(sprintf("  C2:CP filter   -> %d unique sets",
                dplyr::n_distinct(c2_cp$gs_name)))
message(sprintf("  C2:CGP filter  -> %d unique sets",
                dplyr::n_distinct(c2_cgp$gs_name)))
message(sprintf("  C3:TFT filter  -> %d unique sets",
                dplyr::n_distinct(c3_tft$gs_name)))
message(sprintf("  C5:GO:BP filt. -> %d unique sets",
                dplyr::n_distinct(c5_gobp$gs_name)))

# Combine and finalise
# -----------------------------------------------------------------------------
msigdb_sets <- dplyr::bind_rows(
  hallmark,
  c2_cp,
  c2_cgp,
  c3_tft,
  c5_gobp
) %>%
  dplyr::distinct(gs_name, gs_collection, gs_subcollection, mouse_symbol) %>%
  dplyr::filter(!is.na(mouse_symbol), mouse_symbol != "")

# Warn on any empty set
empty_sets <- msigdb_sets %>%
  dplyr::count(gs_name) %>%
  dplyr::filter(n == 0)
if (nrow(empty_sets) > 0) {
  warning("msigdb sets with 0 genes: ", paste(empty_sets$gs_name, collapse = ", "))
}

# Named-list view: gs_name -> unique mouse_symbol vector
msigdb_sets_list <- msigdb_sets %>%
  dplyr::group_by(gs_name) %>%
  dplyr::summarise(genes = list(unique(mouse_symbol)), .groups = "drop") %>%
  tibble::deframe()

# Record msigdbr version as attribute (for reproducibility)
attr(msigdb_sets,      "msigdbr_version") <- as.character(utils::packageVersion("msigdbr"))
attr(msigdb_sets_list, "msigdbr_version") <- as.character(utils::packageVersion("msigdbr"))

# Save
# -----------------------------------------------------------------------------
saveRDS(msigdb_sets,      here::here("results", "msigdb_sets.rds"))
saveRDS(msigdb_sets_list, here::here("results", "msigdb_sets_list.rds"))

message(sprintf(
  "Saved %d MSigDB sets (%d rows, msigdbr %s) to results/.",
  length(msigdb_sets_list),
  nrow(msigdb_sets),
  attr(msigdb_sets, "msigdbr_version")
))

# === interactive sanity checks (not executed by Rscript / source()) ===
if (FALSE) {
  msigdb       <- readRDS(here::here("results", "msigdb_sets.rds"))
  msigdb_list  <- readRDS(here::here("results", "msigdb_sets_list.rds"))

  dplyr::count(msigdb, gs_collection, gs_subcollection) %>% print(n = 50)

  sort(lengths(msigdb_list), decreasing = TRUE) %>% head(20) %>% print()

  # Spot-check a couple of expected sets
  msigdb_list[["HALLMARK_MYC_TARGETS_V1"]] %>% head()
  msigdb_list[["HALLMARK_E2F_TARGETS"]]    %>% head()
}
