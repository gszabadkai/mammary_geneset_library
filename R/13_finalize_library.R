# R/13_finalize_library.R
# =============================================================================
# Phase D step 2 (PLAN.md action point 17): finalize the assembled library.
#
# DECISION (2026-06-19): NO MERGE with the old myc_mouse library. PLAN.md
# originally called for merging the new sets with
# ../fGSEA_genesets-from-kdense/gene_sets_final_annotated.csv (1149 sets,
# ~99% stock GO_BP/Reactome/KEGG/Hallmark). That CSV was a SUPERSEDED earlier
# attempt with generic MSigDB files; the project pivoted to the scRNA-seq atlas
# / curated genelist approach that this library embodies. There are 0 name
# collisions with the new 986 sets and the old content is already regenerated
# under curated names, so a union would only add redundant, differently-named
# duplicates. This script is therefore a documented PASSTHROUGH/finalizer: it
# validates the assembled library and promotes it to the canonical "final_"
# objects that 14_export_gmts.R consumes. The old CSV is intentionally NOT read.
#
# Outputs:
#   results/final_library_sets.rds        - named list, set_name -> mouse symbols
#   results/final_library_provenance.rds  - one row per set
# =============================================================================

source(here::here("R", "00_setup_packages.R"))

# The 9 canonical Category_Primary values (CLAUDE.md section 3). The export step
# maps these 1:1 to the nine category GMTs, so guard against drift / typos here.
.canonical_categories <- c(
  "MitoCarta", "MYC_signatures", "Mammary_development", "Metabolism",
  "Proliferation", "TF_targets", "Biogenesis_discrimination", "Apoptosis",
  "Biogenesis_apoptosis_intersections")

# =============================================================================
# Load the assembled library from 12
# =============================================================================
.sets_path <- here::here("results", "library_sets.rds")
.prov_path <- here::here("results", "library_provenance.rds")
for (p in c(.sets_path, .prov_path)) {
  if (!file.exists(p)) stop("required input missing: ", p,
                            " - run R/12_qc_filter_and_dedup.R first")
}
library_sets       <- readRDS(.sets_path)
library_provenance <- readRDS(.prov_path)

# =============================================================================
# Validation (no merge; passthrough)
# =============================================================================
# 1. Set names unique + non-empty.
if (any(duplicated(names(library_sets)))) {
  stop("duplicate set names in library_sets: ",
       paste(unique(names(library_sets)[duplicated(names(library_sets))]),
             collapse = ", "))
}
.empty <- names(library_sets)[lengths(library_sets) == 0]
if (length(.empty) > 0) stop("empty sets present: ", paste(.empty, collapse = ", "))

# 2. Provenance rows align 1:1 with the set list.
if (!setequal(library_provenance$set_name, names(library_sets))) {
  stop("library_provenance set_names do not match library_sets")
}

# 3. Category_Primary values are exactly the 9 canonical ones (catch drift).
.found_cats <- sort(unique(library_provenance$category_primary))
.unexpected <- setdiff(.found_cats, .canonical_categories)
.missing    <- setdiff(.canonical_categories, .found_cats)
if (length(.unexpected) > 0) {
  stop("unexpected category_primary value(s): ",
       paste(.unexpected, collapse = ", "))
}
if (length(.missing) > 0) {
  warning("canonical category_primary value(s) with no sets: ",
          paste(.missing, collapse = ", "))
}

# =============================================================================
# Passthrough: promote to the canonical final objects (NO merge)
# =============================================================================
final_library_sets       <- library_sets
final_library_provenance <- library_provenance

saveRDS(final_library_sets,
        here::here("results", "final_library_sets.rds"))
saveRDS(final_library_provenance,
        here::here("results", "final_library_provenance.rds"))

message(sprintf(
  "13 complete (passthrough, NO merge): %d sets finalized across %d categories.",
  length(final_library_sets),
  dplyr::n_distinct(final_library_provenance$category_primary)))

# === interactive sanity checks (not executed by Rscript / source()) =========
if (FALSE) {
  cat("final sets:", length(final_library_sets), " (expect 986)\n")
  cat("unique names:", !any(duplicated(names(final_library_sets))), "\n")
  final_library_provenance %>%
    dplyr::count(category_primary) %>%
    dplyr::arrange(dplyr::desc(n)) %>% print(n = Inf)
  # category set matches canonical (order-independent)
  cat("categories == canonical 9:",
      setequal(unique(final_library_provenance$category_primary),
               .canonical_categories), "\n")
}
