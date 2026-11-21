# R/09_build_metabolism_sets.R
# =============================================================================
# Build Category 4 = "Metabolism": a granular, curated bundle of MSigDB pathway
# sets (METAB_*) covering central-carbon, amino-acid, lipid, and nucleotide
# metabolism (PLAN.md action point 11). For fGSEA/GSVA confounder discrimination
# alongside the MYC / biogenesis axes.
#
# This is the metabolism analogue of the 06 mammary signalling block: subset the
# project MSigDB table to a curated list of canonical pathway sets (2-4
# complementary databases per axis) and re-tag them. MSigDB symbols are mouse
# already -> NO ortholog mapping.
#
# The group's curated GS_METAB_* compendium (results/gs_metabolic_sets.rds, 74
# sets, already tagged category_primary = "Metabolism") is a SEPARATE curation
# and is NOT touched here (PLAN: "kept alongside").
#
# Naming: METAB_<AXIS>_<SRC>. The _SRC suffix distinguishes METAB_OXPHOS_* from
# MITOCARTA_OXPHOS, and METAB_* from GS_METAB_*.
#
# Outputs:
#   results/metab_tidy.rds             - bound tidy frame
#   results/metab_sets.rds             - named list, set_name -> mouse symbols
#   results/metab_sets_provenance.rds  - one row per set
# =============================================================================

source(here::here("R", "00_setup_packages.R"))

# Project-wide tags for every set built here
.metab_tier <- "msigdb"
.metab_catP <- "Metabolism"

# =============================================================================
# Helpers: tidy frame -> set list + provenance
# =============================================================================

# Canonical set object: named list of sorted-unique mouse symbols (identical to
# 06/07/08; category-agnostic), redefined here so 09 stands alone.
tidy_to_setlist <- function(tidy) {
  stopifnot(all(c("set_name", "gene") %in% names(tidy)))
  sl <- split(tidy$gene, tidy$set_name)
  lapply(sl, function(g) {
    g <- g[!is.na(g) & g != ""]
    sort(unique(g))
  })
}

# Provenance tibble (one row per set). Columns IDENTICAL to 07/08 so the
# downstream 13/14 bind_rows over all provenance tables stays clean.
metab_tidy_to_provenance <- function(tidy) {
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
      tier             = .metab_tier,
      category_primary = .metab_catP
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
# Curated METAB_* selection (39 sets across 4 axis groups)
# =============================================================================
# All gs_names verified present in msigdb_sets.rds (2026-06-18). Six sets are
# 8-14 genes (below the fgsea-15 floor): kept and tagged "both" - valid GSVA
# membership lists, low fGSEA power (same convention as the 06 signalling block).
metab_map <- tibble::tribble(
  ~set_name,                            ~gs_name,                                          ~axis,                       ~group,
  # --- central carbon -------------------------------------------------------
  "METAB_GLYCOLYSIS_HALLMARK",          "HALLMARK_GLYCOLYSIS",                             "Glycolysis",                "central_carbon",
  "METAB_GLYCOLYSIS_KEGG",              "KEGG_GLYCOLYSIS_GLUCONEOGENESIS",                 "Glycolysis",                "central_carbon",
  "METAB_GLYCOLYSIS_WP",                "WP_GLYCOLYSIS_AND_GLUCONEOGENESIS",               "Glycolysis",                "central_carbon",
  "METAB_TCA_KEGG",                     "KEGG_CITRATE_CYCLE_TCA_CYCLE",                    "TCA cycle",                 "central_carbon",
  "METAB_TCA_REACTOME",                 "REACTOME_CITRIC_ACID_CYCLE_TCA_CYCLE",            "TCA cycle",                 "central_carbon",
  "METAB_PPP_KEGG",                     "KEGG_PENTOSE_PHOSPHATE_PATHWAY",                  "Pentose phosphate",         "central_carbon",
  "METAB_PPP_REACTOME",                 "REACTOME_PENTOSE_PHOSPHATE_PATHWAY",              "Pentose phosphate",         "central_carbon",
  "METAB_OXPHOS_HALLMARK",              "HALLMARK_OXIDATIVE_PHOSPHORYLATION",              "OXPHOS (MSigDB)",           "central_carbon",
  "METAB_OXPHOS_KEGG",                  "KEGG_OXIDATIVE_PHOSPHORYLATION",                  "OXPHOS (MSigDB)",           "central_carbon",
  "METAB_OXPHOS_REACTOME",              "REACTOME_RESPIRATORY_ELECTRON_TRANSPORT",         "OXPHOS (MSigDB)",           "central_carbon",
  # --- amino acid -----------------------------------------------------------
  "METAB_SER_GLY_KEGG",                 "KEGG_GLYCINE_SERINE_AND_THREONINE_METABOLISM",    "Serine-glycine-1C",         "amino_acid",
  "METAB_ONE_CARBON_KEGG",              "KEGG_ONE_CARBON_POOL_BY_FOLATE",                  "Serine-glycine-1C",         "amino_acid",
  "METAB_FOLATE_WP",                    "WP_FOLATE_METABOLISM",                            "Serine-glycine-1C",         "amino_acid",
  "METAB_GLN_GLU_KEGG",                 "KEGG_ALANINE_ASPARTATE_AND_GLUTAMATE_METABOLISM", "Glutamine-glutamate",       "amino_acid",
  "METAB_GLN_GLU_REACTOME",             "REACTOME_GLUTAMATE_AND_GLUTAMINE_METABOLISM",     "Glutamine-glutamate",       "amino_acid",
  "METAB_BCAA_KEGG",                    "KEGG_VALINE_LEUCINE_AND_ISOLEUCINE_DEGRADATION",  "Branched-chain AA",         "amino_acid",
  "METAB_BCAA_REACTOME",                "REACTOME_BRANCHED_CHAIN_AMINO_ACID_CATABOLISM",   "Branched-chain AA",         "amino_acid",
  "METAB_BCAA_WP",                      "WP_LEUCINE_ISOLEUCINE_AND_VALINE_METABOLISM",     "Branched-chain AA",         "amino_acid",
  "METAB_ARG_PRO_KEGG",                 "KEGG_ARGININE_AND_PROLINE_METABOLISM",            "Arginine-proline",          "amino_acid",
  "METAB_UREA_CYCLE_WP",                "WP_UREA_CYCLE_AND_ASSOCIATED_PATHWAYS",           "Arginine-proline",          "amino_acid",
  "METAB_MET_CYS_KEGG",                 "KEGG_CYSTEINE_AND_METHIONINE_METABOLISM",         "Methionine-cysteine",       "amino_acid",
  "METAB_SULFUR_AA_REACTOME",           "REACTOME_SULFUR_AMINO_ACID_METABOLISM",           "Methionine-cysteine",       "amino_acid",
  # --- lipid ----------------------------------------------------------------
  "METAB_FA_SYNTHESIS_WP",              "WP_FATTY_ACID_BIOSYNTHESIS",                      "Fatty acid synthesis",      "lipid",
  "METAB_FA_SYNTHESIS_REACTOME",        "REACTOME_FATTY_ACYL_COA_BIOSYNTHESIS",            "Fatty acid synthesis",      "lipid",
  "METAB_FA_BETAOX_REACTOME",           "REACTOME_MITOCHONDRIAL_FATTY_ACID_BETA_OXIDATION","Fatty acid beta-oxidation", "lipid",
  "METAB_FA_HALLMARK",                  "HALLMARK_FATTY_ACID_METABOLISM",                  "Fatty acid metabolism",     "lipid",
  "METAB_FA_KEGG",                      "KEGG_FATTY_ACID_METABOLISM",                      "Fatty acid metabolism",     "lipid",
  "METAB_CHOLESTEROL_HALLMARK",         "HALLMARK_CHOLESTEROL_HOMEOSTASIS",                "Cholesterol",               "lipid",
  "METAB_CHOLESTEROL_REACTOME",         "REACTOME_CHOLESTEROL_BIOSYNTHESIS",               "Cholesterol",               "lipid",
  "METAB_CHOLESTEROL_WP",               "WP_CHOLESTEROL_METABOLISM",                       "Cholesterol",               "lipid",
  "METAB_PHOSPHOLIPID_REACTOME",        "REACTOME_PHOSPHOLIPID_METABOLISM",                "Phospholipid",              "lipid",
  "METAB_GLYCEROPHOSPHOLIPID_REACTOME", "REACTOME_GLYCEROPHOSPHOLIPID_BIOSYNTHESIS",       "Phospholipid",              "lipid",
  "METAB_GLYCEROPHOSPHOLIPID_KEGG",     "KEGG_GLYCEROPHOSPHOLIPID_METABOLISM",             "Phospholipid",              "lipid",
  # --- nucleotide -----------------------------------------------------------
  "METAB_PURINE_KEGG",                  "KEGG_PURINE_METABOLISM",                          "Purine",                    "nucleotide",
  "METAB_PYRIMIDINE_KEGG",              "KEGG_PYRIMIDINE_METABOLISM",                      "Pyrimidine",                "nucleotide",
  "METAB_PYRIMIDINE_WP",                "WP_PYRIMIDINE_METABOLISM",                        "Pyrimidine",                "nucleotide",
  "METAB_NUCLEOTIDE_REACTOME",          "REACTOME_METABOLISM_OF_NUCLEOTIDES",              "Nucleotide metabolism",     "nucleotide",
  "METAB_NUCLEOTIDE_WP",                "WP_NUCLEOTIDE_METABOLISM",                        "Nucleotide metabolism",     "nucleotide",
  "METAB_NUCLEOTIDE_SALVAGE_REACTOME",  "REACTOME_NUCLEOTIDE_SALVAGE",                     "Nucleotide salvage",        "nucleotide"
)

# =============================================================================
# Reader: subset MSigDB to the curated gs_names and re-tag (mirrors 06's
# read_signalling_sets). MSigDB symbols are mouse already.
# =============================================================================
read_metab_sets <- function(msigdb, map) {
  missing <- setdiff(map$gs_name, unique(msigdb$gs_name))
  if (length(missing) > 0) {
    warning("METAB gs_name(s) absent from msigdb_sets.rds: ",
            paste(missing, collapse = ", "))
  }
  msigdb %>%
    dplyr::filter(gs_name %in% map$gs_name) %>%
    dplyr::inner_join(map, by = "gs_name", relationship = "many-to-many") %>%
    dplyr::transmute(
      set_name    = set_name,
      gene        = mouse_symbol,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "MSIGDB",
      stage       = group,
      method      = "both",
      category    = paste0("metabolism: ", axis),
      description = paste0(
        axis, " | MSigDB ", gs_name, " (", gs_subcollection, ") | both"),
      notes       = NA_character_
    )
}

metab_tidy <- read_metab_sets(.msigdb, metab_map)

# =============================================================================
# Final assembly + save
# =============================================================================
saveRDS(metab_tidy, here::here("results", "metab_tidy.rds"))

metab_sets <- tidy_to_setlist(metab_tidy)
saveRDS(metab_sets, here::here("results", "metab_sets.rds"))

metab_sets_provenance <- metab_tidy_to_provenance(metab_tidy)
saveRDS(metab_sets_provenance, here::here("results", "metab_sets_provenance.rds"))

message(sprintf(
  "09 complete: %d METAB_* sets saved (%d axes across %d groups; %d sets < 15 genes kept as 'both')",
  length(metab_sets),
  dplyr::n_distinct(metab_map$axis),
  dplyr::n_distinct(metab_map$group),
  sum(lengths(metab_sets) < 15)
))

# === interactive sanity checks (not executed by Rscript / source()) =========
if (FALSE) {
  cat("n METAB sets:", length(metab_sets), " (expect 39)\n")

  # per-group and per-source(database) counts
  metab_sets_provenance %>%
    dplyr::mutate(db = stringr::str_extract(set_name, "[^_]+$")) %>%
    dplyr::count(db) %>% print()
  dplyr::count(metab_tidy, stage) %>% print()           # axis groups
  metab_sets_provenance %>% dplyr::count(category) %>% print(n = Inf)

  # size summary; flag the 6 sets below the fgsea floor
  summary(lengths(metab_sets)) %>% print()
  cat("sets < 15 (kept, tagged both):", sum(lengths(metab_sets) < 15), "\n")
  sort(lengths(metab_sets)) %>% head(8) %>% print()

  # no NA/empty genes
  cat("any NA/empty genes:",
      any(is.na(metab_tidy$gene) | metab_tidy$gene == ""), "\n")

  # spot-check membership
  cat("Hk1/Pkm in a glycolysis set:",
      all(c("Hk1") %in% metab_sets[["METAB_GLYCOLYSIS_KEGG"]]),
      any(grepl("Pkm", metab_sets[["METAB_GLYCOLYSIS_HALLMARK"]])), "\n")
  cat("Sdha/Cs in TCA:",
      all(c("Sdha", "Cs") %in% metab_sets[["METAB_TCA_KEGG"]]), "\n")
  # Acadm/Hadha are core beta-ox enzymes; Cpt1a (carnitine shuttle) is a
  # separate Reactome pathway and correctly NOT in this set.
  cat("Acadm/Hadha in FA beta-ox:",
      all(c("Acadm", "Hadha") %in%
            metab_sets[["METAB_FA_BETAOX_REACTOME"]]), "\n")
  cat("Hmgcr in cholesterol:",
      "Hmgcr" %in% metab_sets[["METAB_CHOLESTEROL_REACTOME"]], "\n")
  cat("Hprt/Ppat in nucleotide:",
      any(c("Hprt", "Hprt1") %in% metab_sets[["METAB_PURINE_KEGG"]]), "\n")
}
