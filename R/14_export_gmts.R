# R/14_export_gmts.R
# =============================================================================
# Phase D step 3 (PLAN.md action point 18): export the finalized library to GMT.
#
# Writes:
#   - master mouse GMT (all 986 sets)
#   - nine category mouse GMTs (one per Category_Primary, CLAUDE.md section 3)
#   - parallel human-symbol GMTs (mouse -> human via R/03 mouse_to_human, union)
#   - outputs/qc/provenance_table.csv (one row per set, the master table)
# CHANGELOG.md is maintained by hand (v1.0.1): this script no longer writes it,
# so a re-run cannot overwrite release notes.
#
# GMT line format: set_name <tab> description <tab> gene1 <tab> gene2 ...
# =============================================================================

source(here::here("R", "00_setup_packages.R"))
source(here::here("R", "03_ortholog_utilities.R"))   # mouse_to_human()

.ver <- "v1"

# Ordered Category_Primary -> (number, filename slug) map. Drives the nine
# category GMTs in the canonical CLAUDE.md section-3 order.
.cat_order <- tibble::tribble(
  ~category_primary,                      ~nn,   ~slug,
  "MitoCarta",                            "01",  "mitocarta",
  "MYC_signatures",                       "02",  "myc_signatures",
  "Mammary_development",                  "03",  "mammary_development",
  "Metabolism",                           "04",  "metabolism",
  "Proliferation",                        "05",  "proliferation",
  "TF_targets",                           "06",  "tf_targets",
  "Biogenesis_discrimination",            "07",  "biogenesis_discrimination",
  "Apoptosis",                            "08",  "apoptosis",
  "Biogenesis_apoptosis_intersections",   "09",  "biogenesis_apoptosis_intersections"
)

# =============================================================================
# Helpers
# =============================================================================
# Write a named set list to a GMT. desc_map = named vector set_name -> desc.
.write_gmt <- function(setlist, desc_map, path) {
  if (length(setlist) == 0) {
    writeLines(character(0), path)
    return(0L)
  }
  desc <- unname(desc_map[names(setlist)])
  desc[is.na(desc) | desc == ""] <- "NA"
  lines <- vapply(seq_along(setlist), function(i) {
    paste(c(names(setlist)[i], desc[i], setlist[[i]]), collapse = "\t")
  }, character(1))
  writeLines(lines, path)
  length(lines)
}

.ensure_dir <- function(p) if (!dir.exists(p)) dir.create(p, recursive = TRUE,
                                                          showWarnings = FALSE)

# =============================================================================
# Load finalized library
# =============================================================================
.sets_path <- here::here("results", "final_library_sets.rds")
.prov_path <- here::here("results", "final_library_provenance.rds")
for (p in c(.sets_path, .prov_path)) {
  if (!file.exists(p)) stop("required input missing: ", p,
                            " - run R/13_finalize_library.R first")
}
final_library_sets       <- readRDS(.sets_path)
final_library_provenance <- readRDS(.prov_path)

desc_map <- stats::setNames(final_library_provenance$description,
                            final_library_provenance$set_name)

.gmt_dir   <- here::here("outputs", "gmt")
.cat_dir   <- here::here("outputs", "gmt", "by_category")
.hum_dir   <- here::here("outputs", "gmt", "human")
.humcat_dir<- here::here("outputs", "gmt", "human", "by_category")
invisible(lapply(c(.gmt_dir, .cat_dir, .hum_dir, .humcat_dir), .ensure_dir))

# =============================================================================
# 1-2. Mouse GMTs (master + nine category)
# =============================================================================
master_mouse <- here::here("outputs", "gmt",
                           paste0("mammary_mito_myc_metab_", .ver, "_mouse.gmt"))
n_master <- .write_gmt(final_library_sets, desc_map, master_mouse)
message("14: master mouse GMT: ", n_master, " sets -> ", basename(master_mouse))

for (i in seq_len(nrow(.cat_order))) {
  cp <- .cat_order$category_primary[i]
  cat_set_names <- final_library_provenance$set_name[
    final_library_provenance$category_primary == cp]
  path <- file.path(.cat_dir,
                    paste0(.cat_order$nn[i], "_", .cat_order$slug[i], "_mouse.gmt"))
  n <- .write_gmt(final_library_sets[cat_set_names], desc_map, path)
  message(sprintf("   category %s (%s): %d sets", .cat_order$nn[i], cp, n))
}

# =============================================================================
# 3. Human-symbol parallels (mouse -> human, union)
# =============================================================================
# Per-set mapping; mouse_to_human() auto-appends to outputs/qc/
# ortholog_mapping_report.csv. size_human + n_unmapped_to_human recorded.
human_info <- purrr::map(names(final_library_sets), function(sn) {
  g  <- final_library_sets[[sn]]
  mh <- mouse_to_human(g, set_name = sn, collapse_many_to_one = "union")
  hs <- sort(unique(mh$human_symbol[!is.na(mh$human_symbol) & mh$human_symbol != ""]))
  list(
    genes               = hs,
    size_human          = length(hs),
    n_unmapped_to_human = length(g) - dplyr::n_distinct(mh$mouse_symbol)
  )
})
names(human_info) <- names(final_library_sets)

human_sets  <- purrr::map(human_info, "genes")
human_stats <- tibble::tibble(
  set_name            = names(human_info),
  size_human          = purrr::map_int(human_info, "size_human"),
  n_unmapped_to_human = purrr::map_int(human_info, "n_unmapped_to_human")
)

# keep sets with at least one mapped human symbol
human_sets_use <- human_sets[purrr::map_int(human_sets, length) >= 1L]

master_human <- file.path(.hum_dir,
                          paste0("mammary_mito_myc_metab_", .ver, "_human.gmt"))
n_hmaster <- .write_gmt(human_sets_use, desc_map, master_human)
message("14: master human GMT: ", n_hmaster, " sets (", n_master - n_hmaster,
        " dropped: no human ortholog) -> ", basename(master_human))

for (i in seq_len(nrow(.cat_order))) {
  cp <- .cat_order$category_primary[i]
  cat_set_names <- final_library_provenance$set_name[
    final_library_provenance$category_primary == cp]
  cat_human <- human_sets_use[intersect(names(human_sets_use), cat_set_names)]
  path <- file.path(.humcat_dir,
                    paste0(.cat_order$nn[i], "_", .cat_order$slug[i], "_human.gmt"))
  .write_gmt(cat_human, desc_map, path)
}

# =============================================================================
# 4. Master provenance table
# =============================================================================
provenance_table <- final_library_provenance %>%
  dplyr::left_join(human_stats, by = "set_name") %>%
  dplyr::mutate(n_unmapped_from_human = NA_integer_) %>%   # see note below
  dplyr::select(
    set_name, source, tier, category_primary, category, method,
    fgsea_eligible, gsva_eligible, size_mouse, size_human,
    n_unmapped_to_human, n_unmapped_from_human, description, notes
  )
# n_unmapped_from_human is NA at export: it is a build-time quantity for sets
# created human -> mouse (METABRIC / Pommier / GS_metabolic) and lives in those
# builders' QC, not in this mouse-native library.
readr::write_csv(provenance_table,
                 here::here("outputs", "qc", "provenance_table.csv"))
message("14: provenance_table.csv: ", nrow(provenance_table), " rows")

# (Section 5, which regenerated CHANGELOG.md with the run date, was removed in
# v1.0.1. Update CHANGELOG.md by hand when a release changes the library.)
message("14 complete: GMTs + provenance_table.csv written (", .ver, ").")

# === interactive sanity checks (not executed by Rscript / source()) =========
if (FALSE) {
  # master GMT round-trips
  gl <- readLines(here::here("outputs", "gmt",
                  paste0("mammary_mito_myc_metab_", .ver, "_mouse.gmt")))
  cat("master GMT lines:", length(gl), " (expect", length(final_library_sets), ")\n")
  one <- strsplit(gl[1], "\t")[[1]]
  cat("line 1 set:", one[1], " desc:", one[2], " n genes:", length(one) - 2, "\n")

  # nine category files sum to the master
  catf <- list.files(here::here("outputs", "gmt", "by_category"),
                     pattern = "_mouse.gmt$", full.names = TRUE)
  cat("category files:", length(catf), " total lines:",
      sum(vapply(catf, function(f) length(readLines(f)), integer(1))),
      " (expect", length(final_library_sets), ")\n")

  # human master <= mouse master
  hg <- readLines(here::here("outputs", "gmt", "human",
                  paste0("mammary_mito_myc_metab_", .ver, "_human.gmt")))
  cat("human master lines:", length(hg), " (<= mouse)\n")

  # mapping summary
  prov <- readr::read_csv(here::here("outputs", "qc", "provenance_table.csv"),
                          show_col_types = FALSE)
  cat("mean mapping rate mouse->human:",
      round(mean(1 - prov$n_unmapped_to_human / prov$size_mouse), 3), "\n")
  prov %>% dplyr::filter(size_human == 0) %>% dplyr::count(category_primary) %>% print()
}
