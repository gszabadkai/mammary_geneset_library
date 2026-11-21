# R/11_build_proliferation_controls.R
# =============================================================================
# Build Category 5 = "Proliferation": the cell-cycle / mitotic confounder-
# control bundle (PLAN.md action point 13). A curated, phase-resolved set of
# MSigDB pathway sets (PROLIF_*) so downstream fGSEA/GSVA can separate MYC's
# mitochondrial-biogenesis effects from generic proliferation signal.
#
# Same MSigDB-subset-and-retag pattern as 09 (metabolism) / the 06 signalling
# block. MSigDB symbols are mouse already -> NO ortholog mapping.
#
# NOTE: HALLMARK_MYC_TARGETS_V1/V2 are proliferation-adjacent but belong to
# Category 2 (MYC_signatures), so they are deliberately NOT included here.
#
# Naming: PROLIF_<AXIS>_<SRC>. The _SRC suffix distinguishes complementary
# databases and keeps these distinct from any Hallmark-as-is usage elsewhere.
#
# method is set per set via the size-aware classifier introduced in script 10
# (n>=15 "both"; 5-14 "gsva"; <5 drop). Every set in this bundle is >= 15, so
# all resolve to "both" - the classifier is used for forward consistency.
#
# Outputs:
#   results/prolif_tidy.rds             - bound tidy frame
#   results/prolif_sets.rds             - named list, set_name -> mouse symbols
#   results/prolif_sets_provenance.rds  - one row per set
# =============================================================================

source(here::here("R", "00_setup_packages.R"))

# Project-wide tags for every set built here
.prolif_tier <- "msigdb"
.prolif_catP <- "Proliferation"

# Size-aware method classifier (vectorised; matches script 10). NA = below floor.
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
# 06/07/08/09/10; category-agnostic), redefined here so 11 stands alone.
tidy_to_setlist <- function(tidy) {
  stopifnot(all(c("set_name", "gene") %in% names(tidy)))
  sl <- split(tidy$gene, tidy$set_name)
  lapply(sl, function(g) {
    g <- g[!is.na(g) & g != ""]
    sort(unique(g))
  })
}

# Provenance tibble (one row per set). Columns IDENTICAL to 07/08/09/10 so the
# downstream 13/14 bind_rows over all provenance tables stays clean.
prolif_tidy_to_provenance <- function(tidy) {
  if (!"notes" %in% names(tidy)) tidy$notes <- NA_character_
  tidy %>%
    dplyr::group_by(set_name) %>%
    dplyr::summarise(
      source      = dplyr::first(source),
      category    = dplyr::first(category),
      method      = dplyr::first(method),
      stage       = dplyr::first(stage),
      description = dplyr::first(description),
      notes       = dplyr::first(notes),
      size_mouse  = dplyr::n_distinct(gene[!is.na(gene) & gene != ""]),
      .groups     = "drop"
    ) %>%
    dplyr::mutate(
      tier             = .prolif_tier,
      category_primary = .prolif_catP
    ) %>%
    dplyr::select(
      set_name, source, tier, category_primary, category,
      method, stage, description, size_mouse, notes
    )
}

# =============================================================================
# Load the project MSigDB table
# =============================================================================
.msigdb_path <- here::here("results", "msigdb_sets.rds")
if (!file.exists(.msigdb_path)) {
  stop(".msigdb_path not found: ", .msigdb_path,
       " - run R/01_pull_msigdb.R first")
}
.msigdb <- readRDS(.msigdb_path)

# =============================================================================
# Curated PROLIF_* selection (14 sets across 5 axis groups)
# =============================================================================
# All gs_names verified present in msigdb_sets.rds (2026-06-18). All sizes are
# >= 15 (smallest KEGG_DNA_REPLICATION = 30).
prolif_map <- tibble::tribble(
  ~set_name,                          ~gs_name,                                       ~axis,                  ~group,
  # --- global cell cycle ----------------------------------------------------
  "PROLIF_E2F_HALLMARK",              "HALLMARK_E2F_TARGETS",                          "E2F targets",          "cell_cycle_global",
  "PROLIF_G2M_HALLMARK",              "HALLMARK_G2M_CHECKPOINT",                        "G2/M checkpoint",      "cell_cycle_global",
  "PROLIF_MITOTIC_SPINDLE_HALLMARK",  "HALLMARK_MITOTIC_SPINDLE",                      "Mitotic spindle",      "cell_cycle_global",
  "PROLIF_CELL_CYCLE_KEGG",           "KEGG_CELL_CYCLE",                               "Cell cycle (global)",  "cell_cycle_global",
  "PROLIF_CELL_CYCLE_WP",             "WP_CELL_CYCLE",                                 "Cell cycle (global)",  "cell_cycle_global",
  "PROLIF_CELL_CYCLE_REACTOME",       "REACTOME_CELL_CYCLE_MITOTIC",                   "Cell cycle (global)",  "cell_cycle_global",
  # --- G1/S -----------------------------------------------------------------
  "PROLIF_G1_S_WP",                   "WP_G1_TO_S_CELL_CYCLE_CONTROL",                 "G1/S transition",      "g1_s",
  "PROLIF_G1_S_REACTOME",             "REACTOME_MITOTIC_G1_PHASE_AND_G1_S_TRANSITION", "G1/S transition",      "g1_s",
  # --- G2/M -----------------------------------------------------------------
  "PROLIF_G2M_PHASES_REACTOME",       "REACTOME_MITOTIC_G2_G2_M_PHASES",               "G2/M phases",          "g2_m",
  "PROLIF_G2M_CHECKPOINT_REACTOME",   "REACTOME_G2_M_CHECKPOINTS",                     "G2/M phases",          "g2_m",
  # --- DNA replication ------------------------------------------------------
  "PROLIF_DNA_REPLICATION_KEGG",      "KEGG_DNA_REPLICATION",                          "DNA replication",      "dna_replication",
  "PROLIF_DNA_REPLICATION_REACTOME",  "REACTOME_DNA_REPLICATION",                      "DNA replication",      "dna_replication",
  "PROLIF_DNA_REPLICATION_WP",        "WP_DNA_REPLICATION",                            "DNA replication",      "dna_replication",
  # --- DNA repair (genome maintenance confounder, user decision 2026-06-18) -
  "PROLIF_DNA_REPAIR_HALLMARK",       "HALLMARK_DNA_REPAIR",                           "DNA repair",           "dna_repair"
)

# =============================================================================
# Reader: subset MSigDB to the curated gs_names and re-tag (mirrors 09's
# read_metab_sets). MSigDB symbols are mouse already. method per set via size.
# =============================================================================
read_prolif_sets <- function(msigdb, map) {
  missing <- setdiff(map$gs_name, unique(msigdb$gs_name))
  if (length(missing) > 0) {
    warning("PROLIF gs_name(s) absent from msigdb_sets.rds: ",
            paste(missing, collapse = ", "))
  }
  msigdb %>%
    dplyr::filter(gs_name %in% map$gs_name) %>%
    dplyr::inner_join(map, by = "gs_name", relationship = "many-to-many") %>%
    dplyr::select(set_name, gene = mouse_symbol, gs_name, gs_subcollection,
                  axis, group) %>%
    dplyr::group_by(set_name) %>%
    dplyr::mutate(
      method = .size_method(dplyr::n_distinct(gene[!is.na(gene) & gene != ""]))
    ) %>%
    dplyr::ungroup() %>%
    dplyr::filter(!is.na(method)) %>%      # drop below-floor sets (none expected)
    dplyr::transmute(
      set_name    = set_name,
      gene        = gene,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "MSIGDB",
      stage       = group,
      method      = method,
      category    = paste0("proliferation: ", axis),
      description = paste0(
        axis, " | MSigDB ", gs_name, " (", gs_subcollection, ") | ", method),
      notes       = NA_character_
    )
}

prolif_tidy <- read_prolif_sets(.msigdb, prolif_map)

# =============================================================================
# Final assembly + save
# =============================================================================
saveRDS(prolif_tidy, here::here("results", "prolif_tidy.rds"))

prolif_sets <- tidy_to_setlist(prolif_tidy)
saveRDS(prolif_sets, here::here("results", "prolif_sets.rds"))

prolif_sets_provenance <- prolif_tidy_to_provenance(prolif_tidy)
saveRDS(prolif_sets_provenance,
        here::here("results", "prolif_sets_provenance.rds"))

message(sprintf(
  "11 complete: %d PROLIF_* sets saved (%d axes across %d groups; all >= 15 -> method 'both').",
  length(prolif_sets),
  dplyr::n_distinct(prolif_map$axis),
  dplyr::n_distinct(prolif_map$group)))

# === interactive sanity checks (not executed by Rscript / source()) =========
if (FALSE) {
  cat("n PROLIF sets:", length(prolif_sets), " (expect 14)\n")

  # per-group and per-database counts
  prolif_sets_provenance %>%
    dplyr::mutate(db = stringr::str_extract(set_name, "[^_]+$")) %>%
    dplyr::count(db) %>% print()
  dplyr::count(prolif_tidy, stage) %>% print()           # axis groups
  prolif_sets_provenance %>% dplyr::count(category) %>% print(n = Inf)
  prolif_sets_provenance %>% dplyr::count(method) %>% print()   # expect all both

  # size summary; nothing should be below the fgsea floor here
  summary(lengths(prolif_sets)) %>% print()
  cat("sets < 15 (expect 0):", sum(lengths(prolif_sets) < 15), "\n")
  sort(lengths(prolif_sets)) %>% print()

  # no NA/empty genes
  cat("any NA/empty genes:",
      any(is.na(prolif_tidy$gene) | prolif_tidy$gene == ""), "\n")

  # MYC target Hallmarks must NOT be here (they live in Category 2)
  cat("no MYC_TARGETS sets present (expect TRUE):",
      !any(grepl("MYC", names(prolif_sets))), "\n")

  # spot-check membership
  cat("Mcm2/Mcm5 in DNA replication:",
      all(c("Mcm2", "Mcm5") %in% prolif_sets[["PROLIF_DNA_REPLICATION_KEGG"]]), "\n")
  # NOTE: mouse HALLMARK_G2M_CHECKPOINT carries Ccnb2 (not Ccnb1) + Cdk1/Aurkb/Bub1.
  cat("Cdk1/Ccnb2/Aurkb in G2/M:",
      all(c("Cdk1", "Ccnb2", "Aurkb") %in% prolif_sets[["PROLIF_G2M_HALLMARK"]]), "\n")
  cat("E2f1 in a G1/S set:",
      any(c("E2f1") %in% prolif_sets[["PROLIF_G1_S_WP"]]), "\n")
}
