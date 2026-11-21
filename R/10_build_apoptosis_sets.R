# R/10_build_apoptosis_sets.R
# =============================================================================
# Build the two death-axis categories (PLAN.md action point 12):
#
#   Category 8 = "Apoptosis" - Part A below ADDS a broader curated MSigDB
#     apoptosis membership bundle (APOP_*). The MitoCarta APOPTOSIS_PRO(25)/
#     ANTI(9), the 15 TANG_* modalities, and the 6 CDC_* sets ALREADY EXIST
#     (built by 02/05) and are ALREADY tagged category_primary = "Apoptosis";
#     this script LEAVES THEM UNTOUCHED (same pattern as 09 leaving GS_METAB_*
#     alone). 13/14 binds all provenance and groups by category_primary, so
#     they flow into Category 8 automatically.
#
#   Category 9 = "Biogenesis_apoptosis_intersections" - Part B below: NEW.
#     Intersect the Category-7 biogenesis sets (results/intersection_sets.rds)
#     plus MITOCARTA_NUCLEAR_ENCODED with the cell-death catalogs (apoptosis +
#     the mito-relevant non-apoptotic modalities ferroptosis / MPT-driven
#     necrosis / autophagy-dependent death).
#
# SIZE-AWARE method tag + emission floor (user decision 2026-06-18, BOTH parts):
#   n >= 15 -> method = "both" (fGSEA + GSVA)
#   5 <= n < 15 -> method = "gsva" (emit, GSVA-only; too small for stable fGSEA)
#   n < 5 -> DROP (recorded in QC only; genuine noise)
# This replaces 09's blanket method = "both". NOT retro-applied to 06/07/09 here
# (harmonize those <15 "both" tags in a later pass). The floor of 5 keeps the
# informative small MYC-discrimination intersections available for GSVA.
#
# All inputs are mouse symbols already -> NO ortholog mapping.
#
# Tidy schema:
#   set_name, gene, logFC, padj, source, stage, method, category, description,
#   notes, tier, category_primary
#
# Outputs:
#   results/apoptosis_tidy.rds             - bound tidy frame (Part A + Part B)
#   results/apoptosis_sets.rds             - named list (15 APOP_* + 26 Cat-9)
#   results/apoptosis_sets_provenance.rds  - one row per emitted set
#   outputs/qc/biogenesis_apoptosis_intersections.csv - all 45 Cat-9 combos
# =============================================================================

source(here::here("R", "00_setup_packages.R"))

# Project-wide tags
.apop_tier_msigdb <- "msigdb"          # Part A (APOP_* MSigDB bundle)
.apop_catP        <- "Apoptosis"
.int_tier         <- "intersection"    # Part B (Cat-9 intersections)
.int_catP         <- "Biogenesis_apoptosis_intersections"

# Size-aware method classifier (vectorised). NA = below the emission floor.
.size_method <- function(n) {
  dplyr::case_when(
    n >= 15L ~ "both",
    n >=  5L ~ "gsva",
    TRUE     ~ NA_character_
  )
}

# =============================================================================
# Helpers: tidy frame -> set list + provenance
# =============================================================================

# Canonical set object: named list of sorted-unique mouse symbols (identical to
# 06/07/08/09; category-agnostic), redefined here so 10 stands alone.
tidy_to_setlist <- function(tidy) {
  stopifnot(all(c("set_name", "gene") %in% names(tidy)))
  sl <- split(tidy$gene, tidy$set_name)
  lapply(sl, function(g) {
    g <- g[!is.na(g) & g != ""]
    sort(unique(g))
  })
}

# Provenance tibble (one row per set). Columns IDENTICAL to 07/08/09. This
# script emits TWO category_primary values (Apoptosis + the intersection
# category), so tier + category_primary are read AS COLUMNS of the tidy frame
# rather than from a single script-wide constant.
apop_tidy_to_provenance <- function(tidy) {
  if (!"notes" %in% names(tidy)) tidy$notes <- NA_character_
  tidy %>%
    dplyr::group_by(set_name) %>%
    dplyr::summarise(
      source           = dplyr::first(source),
      tier             = dplyr::first(tier),
      category_primary = dplyr::first(category_primary),
      category         = dplyr::first(category),
      method           = dplyr::first(method),
      stage            = dplyr::first(stage),
      description      = dplyr::first(description),
      notes            = dplyr::first(notes),
      size_mouse       = dplyr::n_distinct(gene[!is.na(gene) & gene != ""]),
      .groups          = "drop"
    ) %>%
    dplyr::select(
      set_name, source, tier, category_primary, category,
      method, stage, description, size_mouse, notes
    )
}

# =============================================================================
# Load inputs
# =============================================================================
.ms_path    <- here::here("results", "msigdb_sets.rds")
.mc_path    <- here::here("results", "mitocarta_sets.rds")
.isets_path <- here::here("results", "intersection_sets.rds")
.tang_path  <- here::here("results", "tang_cell_death_sets.rds")
.cdc_path   <- here::here("results", "cdc_sets.rds")
for (p in c(.ms_path, .mc_path, .isets_path, .tang_path, .cdc_path)) {
  if (!file.exists(p)) stop("required input missing: ", p,
                            " - run the upstream build script first")
}
.msigdb <- readRDS(.ms_path)
.mc     <- readRDS(.mc_path)
.isets  <- readRDS(.isets_path)
.tang   <- readRDS(.tang_path)
.cdc    <- readRDS(.cdc_path)

# =============================================================================
# Part A: Category 8 broader curated MSigDB apoptosis bundle (APOP_*)
# =============================================================================
# Naming re-prefixed APOP_<BRANCH>_<SRC> (same re-prefix practice as METAB_/
# MG_SIG_); the original gs_name is kept verbatim in `description`. Several fine
# intrinsic/extrinsic sets are 6-13 genes: kept and tagged "gsva" (the
# mito-intrinsic detail is the MitoPPS-relevant payload). All sizes verified
# present in msigdb_sets.rds (2026-06-18).
apop_map <- tibble::tribble(
  ~set_name,                          ~gs_name,                                                               ~branch,
  # --- umbrella -------------------------------------------------------------
  "APOP_HALLMARK",                    "HALLMARK_APOPTOSIS",                                                    "umbrella",
  "APOP_KEGG",                        "KEGG_APOPTOSIS",                                                        "umbrella",
  "APOP_REACTOME",                    "REACTOME_APOPTOSIS",                                                    "umbrella",
  "APOP_WP",                          "WP_APOPTOSIS",                                                          "umbrella",
  "APOP_MODULATION_WP",               "WP_APOPTOSIS_MODULATION_AND_SIGNALING",                                 "umbrella",
  # --- intrinsic / mitochondrial -------------------------------------------
  "APOP_INTRINSIC_REACTOME",          "REACTOME_INTRINSIC_PATHWAY_FOR_APOPTOSIS",                              "intrinsic_mito",
  "APOP_MITO_RELEASE_REACTOME",       "REACTOME_RELEASE_OF_APOPTOTIC_FACTORS_FROM_THE_MITOCHONDRIA",           "intrinsic_mito",
  "APOP_BH3_REACTOME",                "REACTOME_BH3_ONLY_PROTEINS_ASSOCIATE_WITH_AND_INACTIVATE_ANTI_APOPTOTIC_BCL_2_MEMBERS", "intrinsic_mito",
  "APOP_CYTOCHROME_C_REACTOME",       "REACTOME_CYTOCHROME_C_MEDIATED_APOPTOTIC_RESPONSE",                     "intrinsic_mito",
  "APOP_APOPTOSOME_REACTOME",         "REACTOME_FORMATION_OF_APOPTOSOME",                                      "intrinsic_mito",
  "APOP_CASPASE_APOPTOSOME_REACTOME", "REACTOME_ACTIVATION_OF_CASPASES_THROUGH_APOPTOSOME_MEDIATED_CLEAVAGE",  "intrinsic_mito",
  "APOP_SMAC_XIAP_REACTOME",          "REACTOME_SMAC_XIAP_REGULATED_APOPTOTIC_RESPONSE",                       "intrinsic_mito",
  # --- extrinsic ------------------------------------------------------------
  "APOP_EXTRINSIC_REACTOME",          "REACTOME_CASPASE_ACTIVATION_VIA_EXTRINSIC_APOPTOTIC_SIGNALLING_PATHWAY", "extrinsic",
  # --- execution / regulation ----------------------------------------------
  "APOP_EXECUTION_REACTOME",          "REACTOME_APOPTOTIC_EXECUTION_PHASE",                                    "execution",
  "APOP_REGULATION_REACTOME",         "REACTOME_REGULATION_OF_APOPTOSIS",                                      "execution"
)

read_apop_sets <- function(msigdb, map) {
  missing <- setdiff(map$gs_name, unique(msigdb$gs_name))
  if (length(missing) > 0) {
    warning("APOP gs_name(s) absent from msigdb_sets.rds: ",
            paste(missing, collapse = ", "))
  }
  msigdb %>%
    dplyr::filter(gs_name %in% map$gs_name) %>%
    dplyr::inner_join(map, by = "gs_name", relationship = "many-to-many") %>%
    dplyr::select(set_name, gene = mouse_symbol, gs_name, gs_subcollection, branch) %>%
    dplyr::group_by(set_name) %>%
    dplyr::mutate(
      method = .size_method(dplyr::n_distinct(gene[!is.na(gene) & gene != ""]))
    ) %>%
    dplyr::ungroup() %>%
    # below the floor (< 5) would be dropped; none expected for this bundle
    dplyr::filter(!is.na(method)) %>%
    dplyr::transmute(
      set_name         = set_name,
      gene             = gene,
      logFC            = NA_real_,
      padj             = NA_real_,
      source           = "MSIGDB",
      stage            = branch,
      method           = method,
      category         = paste0("apoptosis: ", branch),
      description      = paste0(branch, " | MSigDB ", gs_name,
                               " (", gs_subcollection, ") | ", method),
      notes            = NA_character_,
      tier             = .apop_tier_msigdb,
      category_primary = .apop_catP
    )
}

apop_msigdb_tidy <- read_apop_sets(.msigdb, apop_map)

# =============================================================================
# Part B: Category 9 biogenesis x cell-death intersections
# =============================================================================
# Hallmark apoptosis vector used as a Cat-9 crossing catalog (same membership as
# the APOP_HALLMARK set above).
hallmark_apop <- sort(unique(
  .msigdb$mouse_symbol[.msigdb$gs_name == "HALLMARK_APOPTOSIS"]))

# Biogenesis-side operands (names are the set_name LEFT tokens). MITO_NU is the
# full nuclear MitoCarta universe (reference / denominator layer). All biogenesis
# sets are already subsets of MitoCarta, so intersecting with a full death
# catalog already yields the mito-restricted overlap (CDC _MITO variants would be
# redundant; CICD too small) - hence only the full catalogs are crossed.
.bio <- list(
  MYC_MITO           = .isets[["MYC_MITO"]],
  MYC_SPECIFIC_MITO  = .isets[["MYC_SPECIFIC_MITO"]],
  CORE_MITO          = .isets[["CORE_MITO"]],
  DEVELOPMENTAL_MITO = .isets[["DEVELOPMENTAL_MITO"]],
  MITO_NU            = .mc[["MITOCARTA_NUCLEAR_ENCODED"]]
)
# Long form of the left token, for the description text.
.bio_long <- c(MITO_NU = "MITOCARTA_NUCLEAR_ENCODED")

# Death catalogs, grouped by Cat-9 sub-category.
.cat_apop <- list(
  MITOCARTA_APOPTOSIS_PRO   = .mc[["MITOCARTA_APOPTOSIS_PRO"]],
  MITOCARTA_APOPTOSIS_ANTI  = .mc[["MITOCARTA_APOPTOSIS_ANTI"]],
  TANG_APOPTOSIS            = .tang[["TANG_APOPTOSIS"]],
  CDC_PRODEATH_APOPTOSIS    = .cdc[["CDC_PRODEATH_APOPTOSIS"]],
  CDC_PROSURVIVAL_APOPTOSIS = .cdc[["CDC_PROSURVIVAL_APOPTOSIS"]],
  HALLMARK_APOPTOSIS        = hallmark_apop
)
.cat_mito <- list(
  TANG_FERROPTOSIS                    = .tang[["TANG_FERROPTOSIS"]],
  TANG_MPT_DRIVEN_NECROSIS            = .tang[["TANG_MPT_DRIVEN_NECROSIS"]],
  TANG_AUTOPHAGY_DEPENDENT_CELL_DEATH = .tang[["TANG_AUTOPHAGY_DEPENDENT_CELL_DEATH"]]
)
.all_cats <- c(.cat_apop, .cat_mito)   # for right-hand size lookup

.combo_groups <- list(
  list(cats = .cat_apop, label = "biogenesis x apoptosis"),
  list(cats = .cat_mito, label = "biogenesis x mito-death")
)

# Redundancy guard for the MITO_NU (whole nuclear MitoCarta) reference operand.
# MITO_NU n <catalog> is only informative when the catalog is NOT already a
# MitoCarta-restricted set: MITOCARTA_APOPTOSIS_PRO/ANTI are MitoCarta-native, so
# the intersection just reproduces them; and CDC_PRODEATH/PROSURVIVAL_APOPTOSIS
# already have pre-built _MITO variants (CDC_*_APOPTOSIS_MITO) that MITO_NU n CDC
# duplicates exactly. Confirmed by Jaccard QC (J = 1.0). These four MITO_NU
# crossings are therefore skipped (the same crossings remain informative for the
# discriminating biogenesis operands MYC_MITO / CORE_MITO / ... which are proper
# MitoCarta subsets). MITO_NU n {TANG_*, HALLMARK_APOPTOSIS} stay - genuinely
# novel mito-restricted sets.
.mito_nu_redundant <- c("MITOCARTA_APOPTOSIS_PRO", "MITOCARTA_APOPTOSIS_ANTI",
                        "CDC_PRODEATH_APOPTOSIS", "CDC_PROSURVIVAL_APOPTOSIS")
.is_redundant <- function(ltok, rname) {
  ltok == "MITO_NU" && rname %in% .mito_nu_redundant
}

# Build the full 5 x 9 = 45 combo spec list (left token, right catalog, genes).
cat9_specs <- list()
for (grp in .combo_groups) {
  for (ltok in names(.bio)) {
    for (rname in names(grp$cats)) {
      genes <- sort(intersect(.bio[[ltok]], grp$cats[[rname]]))
      cat9_specs[[length(cat9_specs) + 1L]] <- list(
        left = ltok, right = rname, category = grp$label, genes = genes,
        redundant = .is_redundant(ltok, rname))
    }
  }
}

# QC frame: ALL 45 combos with size + method tag + emitted flag. Surfaces the
# < 5 dropped combos, the both/gsva split, and the 4 redundant MITO_NU skips.
cat9_qc <- purrr::map_dfr(cat9_specs, function(sp) {
  n <- length(sp$genes)
  m <- .size_method(n)
  status <- if (sp$redundant) "redundant" else dplyr::coalesce(m, "DROP")
  tibble::tibble(
    left_set      = sp$left,
    right_catalog = sp$right,
    category      = sp$category,
    size          = n,
    method        = status,
    emitted       = !sp$redundant & !is.na(m)
  )
})
readr::write_csv(
  cat9_qc,
  here::here("outputs", "qc", "biogenesis_apoptosis_intersections.csv"))
message("10: wrote outputs/qc/biogenesis_apoptosis_intersections.csv (",
        nrow(cat9_qc), " combos; ", sum(cat9_qc$emitted), " emitted, ",
        sum(cat9_qc$method == "redundant"), " redundant, ",
        sum(cat9_qc$method == "DROP"), " dropped < 5)")

# Emit tidy rows for combos at or above the floor (skipping redundant MITO_NU).
cat9_tidy_parts <- purrr::map(cat9_specs, function(sp) {
  if (sp$redundant) return(NULL)
  n <- length(sp$genes)
  m <- .size_method(n)
  if (is.na(m)) return(NULL)
  set_name  <- paste0(sp$left, "_AND_", sp$right)
  left_full <- if (sp$left %in% names(.bio_long)) .bio_long[[sp$left]] else sp$left
  desc <- paste0(left_full, " (", length(.bio[[sp$left]]), ") n ",
                 sp$right, " (", length(.all_cats[[sp$right]]), ") = ", n,
                 " | ", m)
  notes <- if (sp$left == "MITO_NU") {
    paste0("MITO_NU = whole nuclear MitoCarta universe; mito-apoptosis ",
           "reference layer, not biogenesis-discriminating per se.")
  } else if (startsWith(sp$left, "MYC") && m == "gsva") {
    paste0("Small overlap: MYC mito-biogenesis program weakly intersects ",
           "curated death machinery; retained as GSVA-only set.")
  } else {
    NA_character_
  }
  tibble::tibble(
    set_name         = set_name,
    gene             = sp$genes,
    logFC            = NA_real_,
    padj             = NA_real_,
    source           = "INTERSECTION",
    stage            = "integrated",
    method           = m,
    category         = sp$category,
    description      = desc,
    notes            = notes,
    tier             = .int_tier,
    category_primary = .int_catP
  )
})
cat9_tidy <- dplyr::bind_rows(purrr::compact(cat9_tidy_parts))

# =============================================================================
# Final assembly + save
# =============================================================================
apoptosis_tidy <- dplyr::bind_rows(apop_msigdb_tidy, cat9_tidy)
saveRDS(apoptosis_tidy, here::here("results", "apoptosis_tidy.rds"))

apoptosis_sets <- tidy_to_setlist(apoptosis_tidy)
saveRDS(apoptosis_sets, here::here("results", "apoptosis_sets.rds"))

apoptosis_sets_provenance <- apop_tidy_to_provenance(apoptosis_tidy)
saveRDS(apoptosis_sets_provenance,
        here::here("results", "apoptosis_sets_provenance.rds"))

message(sprintf(
  "10 complete: %d sets saved (%d APOP_* Category-8 + %d Category-9 intersections).",
  length(apoptosis_sets),
  dplyr::n_distinct(apop_msigdb_tidy$set_name),
  dplyr::n_distinct(cat9_tidy$set_name)))

# === interactive sanity checks (not executed by Rscript / source()) =========
if (FALSE) {
  cat("n emitted sets:", length(apoptosis_sets),
      " (expect 41: 15 APOP_* + 26 Cat-9)\n")

  # per category_primary + per method
  apoptosis_sets_provenance %>% dplyr::count(category_primary) %>% print()
  apoptosis_sets_provenance %>%
    dplyr::count(category_primary, method) %>% print(n = Inf)

  # APOP_* bundle: 8 both + 7 gsva, none dropped
  apoptosis_sets_provenance %>%
    dplyr::filter(category_primary == "Apoptosis") %>%
    dplyr::select(set_name, size_mouse, method, stage) %>%
    dplyr::arrange(size_mouse) %>% print(n = Inf)

  # Cat-9 QC: 45 combos, 26 emitted, 4 redundant (MITO_NU dups), 15 dropped < 5
  qc <- readr::read_csv(
    here::here("outputs", "qc", "biogenesis_apoptosis_intersections.csv"),
    show_col_types = FALSE)
  qc %>% dplyr::count(method) %>% print()
  qc %>% dplyr::filter(emitted) %>%
    dplyr::arrange(dplyr::desc(size)) %>% print(n = Inf)
  qc %>% dplyr::filter(!emitted) %>% print(n = Inf)   # the < 5 near-disjoint set

  # no NA/empty genes anywhere
  cat("any NA/empty genes:",
      any(is.na(apoptosis_tidy$gene) | apoptosis_tidy$gene == ""), "\n")

  # spot-checks. NOTE: HALLMARK_APOPTOSIS is effector/executioner-biased - it
  # contains Casp3/Casp8/Bax/Bid but NOT the anti-apoptotic Bcl2 (nor Bak1/Cycs/
  # Apaf1), so assert only on genes that are genuinely present.
  cat("Casp3/Casp8/Bax in APOP_HALLMARK:",
      all(c("Casp3", "Casp8", "Bax") %in% apoptosis_sets[["APOP_HALLMARK"]]), "\n")
  cat("Bcl2 correctly absent from APOP_HALLMARK:",
      !("Bcl2" %in% apoptosis_sets[["APOP_HALLMARK"]]), "\n")
  cat("Cycs/Bid in APOP_MITO_RELEASE_REACTOME:",
      any(c("Cycs", "Bid") %in% apoptosis_sets[["APOP_MITO_RELEASE_REACTOME"]]), "\n")
  # an intersection set is a subset of both parents
  s <- apoptosis_sets[["MITO_NU_AND_TANG_APOPTOSIS"]]
  cat("MITO_NU_AND_TANG_APOPTOSIS subset of both parents:",
      all(s %in% .mc[["MITOCARTA_NUCLEAR_ENCODED"]]) &&
        all(s %in% .tang[["TANG_APOPTOSIS"]]), "\n")
}
