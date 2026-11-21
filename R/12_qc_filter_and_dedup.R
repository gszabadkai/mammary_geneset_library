# R/12_qc_filter_and_dedup.R
# =============================================================================
# Phase D step 1 (PLAN.md action point 16): assemble every builder output into
# one harmonized library, QC it, and write the artifacts that 13/14 consume.
#
# Does:
#   1. Load the 13 leaf builder set lists + provenance tables.
#   2. Harmonize provenance to one 10-column schema (legacy 7-col tables gain
#      method/stage/description) and record each set's origin file.
#   3. Within-set dedup (sort/unique) and recompute authoritative size_mouse.
#   4. Collapse any duplicate set_names across files (keep first; report) so the
#      master GMT has unique names.
#   5. Assign method to the 294 legacy (untagged) sets, SIZE-AWARE (matches the
#      scripts 10/11 policy): 15-500 -> both; >500 -> gsva; 5-14 -> gsva.
#      Existing method tags are preserved.
#   6. Eligibility flags (SIZE-based, authoritative for feasibility, so a small
#      fGSEA-tagged set is not orphaned - it stays gsva_eligible):
#         fgsea_eligible = 15 <= n <= 500
#         gsva_eligible  = n >= 5   (GSVA is upper-bound-exempt; floor 5)
#   7. Size filter: HARD-DROP only n < 5 (user decision 2026-06-18). The 5-14
#      sets deliberately kept in 10/11 survive as gsva-only.
#   8. Pairwise Jaccard over kept sets; flag pairs J > 0.7; size-distribution +
#      Jaccard-overlap QC figures.
#
# Outputs:
#   results/library_sets.rds              - filtered named list (n >= 5)
#   results/library_provenance.rds        - one row per kept set (+ flags, origin)
#   outputs/qc/dropped_small_sets.csv     - the n < 5 sets removed
#   outputs/qc/name_collisions.csv        - duplicate set_names collapsed (if any)
#   outputs/qc/jaccard_high_overlap_pairs.csv - pairs with Jaccard > 0.7
#   outputs/qc/library_size_distribution.png
#   outputs/qc/jaccard_high_overlap_heatmap.png
# =============================================================================

source(here::here("R", "00_setup_packages.R"))

.size_floor   <- 5L     # hard drop below this (unusable even for GSVA)
.fgsea_min    <- 15L
.fgsea_max    <- 500L
.jaccard_flag <- 0.7

# The 13 leaf builders (msigdb_sets.rds is the raw MSigDB tibble, NOT a set list,
# and is excluded). Each has results/<name>_sets.rds + _sets_provenance.rds.
.leaf <- c("mitocarta", "myc_signature", "mammary_dev", "metabric", "pommier",
           "metab", "gs_metabolic", "prolif", "tf_target", "intersection",
           "apoptosis", "tang_cell_death", "cdc")

# Canonical 10-column provenance schema shared across builders.
.prov_cols <- c("set_name", "source", "tier", "category_primary", "category",
                "method", "stage", "description", "size_mouse", "notes")

# Size-aware method for legacy (untagged) sets. NA below the floor (will drop).
.assign_method_by_size <- function(n) {
  dplyr::case_when(
    n <  .size_floor ~ NA_character_,
    n <  .fgsea_min  ~ "gsva",
    n <= .fgsea_max  ~ "both",
    TRUE             ~ "gsva"
  )
}

# =============================================================================
# Step 1-2: load + harmonize
# =============================================================================
.load_leaf <- function(b) {
  sp <- here::here("results", paste0(b, "_sets.rds"))
  pp <- here::here("results", paste0(b, "_sets_provenance.rds"))
  if (!file.exists(sp) || !file.exists(pp)) {
    stop("missing builder output for '", b, "': ", sp, " / ", pp)
  }
  list(sets = readRDS(sp), prov = readRDS(pp), file = b)
}
leaf_data <- lapply(.leaf, .load_leaf)
names(leaf_data) <- .leaf

# Harmonize each provenance to the canonical schema + origin_file column.
harmonize_prov <- function(p, file) {
  for (col in .prov_cols) if (!col %in% names(p)) p[[col]] <- NA
  p %>%
    dplyr::mutate(
      size_mouse = as.integer(size_mouse),
      origin_file = file
    ) %>%
    dplyr::select(dplyr::all_of(.prov_cols), origin_file)
}
prov_all <- purrr::map_dfr(leaf_data, ~ harmonize_prov(.x$prov, .x$file))

# Assemble all set lists into one named list (origin order preserved).
sets_all <- purrr::reduce(lapply(leaf_data, function(x) x$sets), c)

# =============================================================================
# Step 3: within-set dedup + recompute authoritative size
# =============================================================================
sets_all <- lapply(sets_all, function(g) {
  g <- g[!is.na(g) & g != ""]
  sort(unique(g))
})

# =============================================================================
# Step 4: collapse duplicate set_names across (or within) files
# =============================================================================
# After the 02 fix this should be empty, but the assembly must guarantee unique
# names for the GMT. Keep the FIRST occurrence; report the rest.
dup_names <- unique(names(sets_all)[duplicated(names(sets_all))])
collision_rows <- if (length(dup_names) > 0) {
  purrr::map_dfr(dup_names, function(nm) {
    files <- prov_all$origin_file[prov_all$set_name == nm]
    tibble::tibble(set_name = nm,
                   n_occurrences = sum(names(sets_all) == nm),
                   origin_files = paste(unique(files), collapse = "; "))
  })
} else {
  tibble::tibble(set_name = character(), n_occurrences = integer(),
                 origin_files = character())
}
if (length(dup_names) > 0) {
  message("12: collapsing ", length(dup_names),
          " duplicate set_name(s) (kept first): ",
          paste(dup_names, collapse = ", "))
  keep <- !duplicated(names(sets_all))
  sets_all <- sets_all[keep]
}
prov_all <- prov_all %>% dplyr::distinct(set_name, .keep_all = TRUE)
readr::write_csv(collision_rows,
                 here::here("outputs", "qc", "name_collisions.csv"))

# Authoritative size from the deduped set list; align provenance row order.
size_tbl <- tibble::tibble(set_name = names(sets_all),
                           n = lengths(sets_all))
prov_all <- prov_all %>%
  dplyr::inner_join(size_tbl, by = "set_name") %>%
  dplyr::mutate(size_mouse = as.integer(n)) %>%
  dplyr::select(-n)

# =============================================================================
# Step 5-6: method assignment + eligibility flags
# =============================================================================
prov_all <- prov_all %>%
  dplyr::mutate(
    method = dplyr::coalesce(method, .assign_method_by_size(size_mouse)),
    # legacy sets had no description: synthesize from source/category so the
    # export description field is never empty (PLAN action point 18).
    description = dplyr::coalesce(
      description,
      paste0(source, " | ", category, " | ", method)),
    fgsea_eligible = size_mouse >= .fgsea_min & size_mouse <= .fgsea_max,
    gsva_eligible  = size_mouse >= .size_floor
  )

# =============================================================================
# Step 7: size filter (hard-drop n < 5 only)
# =============================================================================
dropped <- prov_all %>% dplyr::filter(size_mouse < .size_floor)
readr::write_csv(
  dropped %>% dplyr::select(set_name, origin_file, category_primary,
                            size_mouse, method),
  here::here("outputs", "qc", "dropped_small_sets.csv"))

keep_names <- prov_all$set_name[prov_all$size_mouse >= .size_floor]
library_sets <- sets_all[keep_names]
library_provenance <- prov_all %>%
  dplyr::filter(set_name %in% keep_names) %>%
  dplyr::select(set_name, source, tier, category_primary, category, method,
                stage, description, size_mouse, fgsea_eligible, gsva_eligible,
                notes, origin_file)

saveRDS(library_sets, here::here("results", "library_sets.rds"))
saveRDS(library_provenance, here::here("results", "library_provenance.rds"))

message(sprintf(
  "12: assembled %d sets; dropped %d (< %d genes); kept %d. fGSEA-eligible %d, GSVA-eligible %d.",
  length(sets_all), nrow(dropped), .size_floor, length(library_sets),
  sum(library_provenance$fgsea_eligible),
  sum(library_provenance$gsva_eligible)))

# =============================================================================
# Step 8a: pairwise Jaccard (sparse incidence matrix) + flag J > 0.7
# =============================================================================
genes <- sort(unique(unlist(library_sets, use.names = FALSE)))
long_g <- unlist(library_sets, use.names = FALSE)
long_s <- rep(names(library_sets), lengths(library_sets))
M <- Matrix::sparseMatrix(
  i = match(long_g, genes),
  j = match(long_s, names(library_sets)),
  x = 1,
  dims = c(length(genes), length(library_sets)),
  dimnames = list(genes, names(library_sets)))

inter <- as.matrix(Matrix::crossprod(M))   # sets x sets intersection counts
ssz   <- diag(inter)
ut    <- which(upper.tri(inter) & inter > 0, arr.ind = TRUE)
jac   <- inter[ut] / (ssz[ut[, 1]] + ssz[ut[, 2]] - inter[ut])
pair_tbl <- tibble::tibble(
  set_a   = colnames(inter)[ut[, 1]],
  set_b   = colnames(inter)[ut[, 2]],
  n_a     = ssz[ut[, 1]],
  n_b     = ssz[ut[, 2]],
  n_shared = inter[ut],
  jaccard = jac
) %>%
  dplyr::left_join(
    library_provenance %>% dplyr::select(set_a = set_name, cat_a = category_primary),
    by = "set_a") %>%
  dplyr::left_join(
    library_provenance %>% dplyr::select(set_b = set_name, cat_b = category_primary),
    by = "set_b")

high_pairs <- pair_tbl %>%
  dplyr::filter(jaccard > .jaccard_flag) %>%
  dplyr::arrange(dplyr::desc(jaccard))
readr::write_csv(high_pairs,
                 here::here("outputs", "qc", "jaccard_high_overlap_pairs.csv"))
message(sprintf("12: %d set pairs with Jaccard > %.2f flagged.",
                nrow(high_pairs), .jaccard_flag))

# =============================================================================
# Step 8b: QC figures (saved last; guarded so a plot failure never blocks data)
# =============================================================================
tryCatch({
  size_p <- library_provenance %>%
    ggplot2::ggplot(ggplot2::aes(x = category_primary, y = size_mouse)) +
    ggplot2::geom_boxplot(outlier.size = 0.6, fill = "grey85") +
    ggplot2::geom_hline(yintercept = c(.fgsea_min, .fgsea_max),
                        linetype = "dashed", colour = "firebrick") +
    ggplot2::scale_y_log10() +
    ggplot2::labs(
      title = "Library set sizes by category (dashed = fGSEA 15-500 window)",
      x = NULL, y = "set size (mouse genes, log10)") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
  ggplot2::ggsave(
    here::here("outputs", "qc", "library_size_distribution.png"),
    size_p, width = 12, height = 6.75, dpi = 300)
}, error = function(e) message("12: size-distribution figure skipped: ", conditionMessage(e)))

tryCatch({
  hi_sets <- sort(unique(c(high_pairs$set_a, high_pairs$set_b)))
  if (length(hi_sets) >= 2) {
    sub <- inter[hi_sets, hi_sets, drop = FALSE]
    jm  <- sub / (outer(diag(sub), diag(sub), "+") - sub)   # full Jaccard matrix
    diag(jm) <- 1
    hm_df <- as.data.frame(as.table(jm))
    names(hm_df) <- c("set_a", "set_b", "jaccard")
    hp <- ggplot2::ggplot(hm_df,
            ggplot2::aes(set_a, set_b, fill = jaccard)) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_viridis_c(limits = c(0, 1)) +
      ggplot2::labs(title = sprintf("Jaccard among %d sets in J > %.2f pairs",
                                    length(hi_sets), .jaccard_flag),
                    x = NULL, y = NULL) +
      ggplot2::theme_minimal(base_size = 7) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
    ggplot2::ggsave(
      here::here("outputs", "qc", "jaccard_high_overlap_heatmap.png"),
      hp, width = 14, height = 12, dpi = 200, limitsize = FALSE)
  } else {
    message("12: <2 sets in high-overlap pairs; Jaccard heatmap skipped.")
  }
}, error = function(e) message("12: Jaccard heatmap skipped: ", conditionMessage(e)))

# === interactive sanity checks (not executed by Rscript / source()) =========
if (FALSE) {
  cat("library sets:", length(library_sets), "\n")
  cat("provenance rows:", nrow(library_provenance), "\n")
  cat("unique names (expect TRUE):", !any(duplicated(names(library_sets))), "\n")

  # per category_primary + eligibility tallies
  library_provenance %>% dplyr::count(category_primary) %>% print(n = Inf)
  library_provenance %>% dplyr::count(method) %>% print()
  library_provenance %>%
    dplyr::summarise(fgsea = sum(fgsea_eligible), gsva = sum(gsva_eligible),
                     n = dplyr::n()) %>% print()

  # every kept set must be gsva_eligible (n >= 5)
  cat("all kept sets gsva_eligible (expect TRUE):",
      all(library_provenance$gsva_eligible), "\n")
  # no method should be NA after assignment
  cat("any NA method (expect FALSE):", any(is.na(library_provenance$method)), "\n")

  # dropped small sets + collisions
  readr::read_csv(here::here("outputs", "qc", "dropped_small_sets.csv"),
                  show_col_types = FALSE) %>% dplyr::count(origin_file) %>% print()
  readr::read_csv(here::here("outputs", "qc", "name_collisions.csv"),
                  show_col_types = FALSE) %>% print()

  # top Jaccard pairs
  readr::read_csv(here::here("outputs", "qc", "jaccard_high_overlap_pairs.csv"),
                  show_col_types = FALSE) %>% head(20) %>% print()
}
