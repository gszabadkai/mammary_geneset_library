# R/08_build_intersection_sets.R
# =============================================================================
# Build Category 7 = "Biogenesis_discrimination": the oncogenic-vs-developmental
# mitochondrial set algebra (PLAN.md action point 10, Decision-4 pass-1).
#
# Discriminates MYC-driven (oncogenic) from ER-driven (developmental) and
# PGC1a-axis (core) mitochondrial biogenesis by intersecting the generic TF
# target lane from 07 with full MitoCarta, then taking set differences /
# intersections of the three axes. Outputs also feed Category 9 (apoptosis
# intersections) in script 10.
#
# <TF>_targets = union(DoRothEA A/B/C, ChIP-Atlas top-500, MSigDB C3:TFT)
# ("use all" - user decision 2026-06-18). MSigDB touches only MYC/NRF1, an
# asymmetry quantified at ~+24 mito genes on MYC_MITO. We therefore carry a
# per-gene source_support (1-3) + which-sources detail, and write a robust
# recomputation of every set at support>=2 to QC, so the asymmetry is
# auditable and reversible. The PRIMARY sets still use the full union.
#
# All inputs are mouse symbols already (TF targets, MitoCarta, METABRIC which
# was mapped human->mouse in its own build) -> NO ortholog mapping here.
#
# Tidy schema (extends 06/07 with two transparency columns):
#   set_name, gene, logFC, padj, source, stage, method, category, description,
#   notes, source_support, support_detail
#
# Outputs:
#   results/intersection_tidy.rds             - bound tidy frame
#   results/intersection_sets.rds             - named list, gated size >= 15
#   results/intersection_sets_provenance.rds  - one row per emitted set
#   outputs/qc/biogenesis_discrimination_support.csv - support>=2 robust sizes
# =============================================================================

source(here::here("R", "00_setup_packages.R"))

# Project-wide tags for every set built here
.int_tier <- "intersection"
.int_catP <- "Biogenesis_discrimination"

# Size gate: a set is emitted as a usable gene set only if it has >= 15 genes.
# Sets below the gate are still reported in the QC support table (a near-empty
# discovery set is itself evidence for the exclusivity model).
.int_min <- 15L

# =============================================================================
# Helpers: tidy frame -> set list + provenance
# =============================================================================

# Canonical set object: named list of sorted-unique mouse symbols (identical to
# 06/07; category-agnostic), redefined here so 08 stands alone.
tidy_to_setlist <- function(tidy) {
  stopifnot(all(c("set_name", "gene") %in% names(tidy)))
  sl <- split(tidy$gene, tidy$set_name)
  lapply(sl, function(g) {
    g <- g[!is.na(g) & g != ""]
    sort(unique(g))
  })
}

# Provenance tibble (one row per set). Columns IDENTICAL to 07's so the
# downstream 13/14 bind_rows over all provenance tables stays clean. The
# per-gene source-support summary is folded into `notes`; the full robust
# recomputation lives in the QC CSV.
intersection_tidy_to_provenance <- function(tidy) {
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
      tier             = .int_tier,
      category_primary = .int_catP
    ) %>%
    dplyr::select(
      set_name, source, tier, category_primary, category,
      method, stage, description, size_mouse, notes
    )
}

# =============================================================================
# Load inputs
# =============================================================================
.tf_path <- here::here("results", "tf_target_sets.rds")
.mc_path <- here::here("results", "mitocarta_sets.rds")
.mb_path <- here::here("results", "metabric_sets.rds")
for (p in c(.tf_path, .mc_path, .mb_path)) {
  if (!file.exists(p)) stop("required input missing: ", p,
                            " - run the upstream build script first")
}
.tf_sets <- readRDS(.tf_path)
.mc      <- readRDS(.mc_path)
.mb      <- readRDS(.mb_path)

MITO <- .mc[["MITOCARTA_ALL"]]                       # 1037 mouse symbols

# =============================================================================
# Step 1: per-TF target union + source map
# =============================================================================
# For each roster TF, gather genes from the three generic-lane sources present
# in tf_target_sets (DoRothEA A/B/C, ChIP-Atlas, MSigDB), keeping a long
# gene -> source map so every downstream gene can be tagged with the number of
# distinct sources (across the relevant TFs) that support it. PPARGC1A is
# excluded (no DoRothEA regulon); the PGC1a axis is union(ESRRA, NRF1, GABPA).
.int_roster <- c("MYC", "E2F1", "ESR1", "ESRRA", "NRF1", "GABPA")
.gen_srcs   <- c(DOROTHEA = "_DOROTHEA_ABC",
                 CHIPATLAS = "_CHIPATLAS",
                 MSIGDB    = "_MSIGDB")

# Long table: tf, src, gene (one row per (tf, src, gene)).
tf_gene_src <- purrr::imap_dfr(
  purrr::set_names(.int_roster),
  function(tf, .nm) {
    purrr::imap_dfr(.gen_srcs, function(suffix, src) {
      nm <- paste0("TFT_", tf, suffix)
      if (!nm %in% names(.tf_sets)) return(NULL)
      g <- .tf_sets[[nm]]
      if (length(g) == 0) return(NULL)
      tibble::tibble(tf = tf, src = src, gene = g)
    })
  }
)

# Per-TF target union (named list TF -> character vector).
tf_targets <- split(tf_gene_src$gene, tf_gene_src$tf) |>
  lapply(function(g) sort(unique(g)))

# Convenience axis target vectors.
.t_myc   <- tf_targets[["MYC"]]
.t_esr1  <- tf_targets[["ESR1"]]
.t_e2f1  <- tf_targets[["E2F1"]]
.t_pgc1  <- sort(unique(c(tf_targets[["ESRRA"]],
                          tf_targets[["NRF1"]],
                          tf_targets[["GABPA"]])))   # PGC1a axis

# --- source-support annotator ------------------------------------------------
# Given a set of genes and the TF(s) whose targets define membership, return a
# per-gene tibble with source_support (number of DISTINCT generic sources, among
# the relevant TFs, that contained the gene) and a human-readable support_detail
# string "TF:SRC1|SRC2; TF2:SRC3". `tfs = NULL` uses all roster TFs (used for
# intersection sets that draw on more than one axis).
.annotate_support <- function(genes, tfs = NULL) {
  src_tbl <- if (is.null(tfs)) tf_gene_src else
    dplyr::filter(tf_gene_src, tf %in% tfs)
  hits <- src_tbl %>%
    dplyr::filter(gene %in% genes) %>%
    dplyr::distinct(tf, src, gene)
  per_gene <- hits %>%
    dplyr::group_by(gene) %>%
    dplyr::summarise(
      source_support = dplyr::n_distinct(src),
      support_detail = paste(
        sort(unique(paste0(tf, ":", src))), collapse = "; "),
      .groups = "drop"
    )
  tibble::tibble(gene = genes) %>%
    dplyr::left_join(per_gene, by = "gene") %>%
    dplyr::mutate(
      source_support = dplyr::coalesce(source_support, 0L),
      support_detail = dplyr::coalesce(support_detail, NA_character_)
    )
}

# --- tidy-row constructor for one emitted intersection set -------------------
# Builds the full tidy schema for a set, attaching per-gene source support.
.make_set <- function(set_name, genes, category, description,
                      tfs = NULL, notes = NA_character_) {
  genes <- sort(unique(genes[!is.na(genes) & genes != ""]))
  if (length(genes) == 0) return(NULL)
  sup <- .annotate_support(genes, tfs = tfs)
  tibble::tibble(
    set_name       = set_name,
    gene           = sup$gene,
    logFC          = NA_real_,
    padj           = NA_real_,
    source         = "INTERSECTION",
    stage          = "integrated",
    method         = "both",
    category       = category,
    description    = description,
    notes          = notes,
    source_support = sup$source_support,
    support_detail = sup$support_detail
  )
}

# =============================================================================
# Step 2-3: base axes + pass-1 algebra
# =============================================================================
MYC_MITO <- intersect(.t_myc,  MITO)
DEV_MITO <- intersect(.t_esr1, MITO)   # DEVELOPMENTAL_MITO (ER-associated)
CORE_MITO <- intersect(.t_pgc1, MITO)  # PGC1a axis

.ercaveat <- paste0(
  "Caveat: ER's broad cistrome makes DEVELOPMENTAL_MITO large/noisier - ",
  "read fGSEA as 'ER-associated', not 'ER-driven'.")

# spec list: each entry = list(name, genes, category, description, tfs)
algebra_specs <- list(
  list("MYC_MITO", MYC_MITO,
       "axis: oncogenic (MYC) mito",
       "MYC targets (DoRothEA A/B/C u ChIP-Atlas u MSigDB) n MitoCarta | both",
       "MYC"),
  list("DEVELOPMENTAL_MITO", DEV_MITO,
       "axis: developmental (ER) mito",
       paste0("ESR1 targets n MitoCarta | ", .ercaveat, " | both"),
       "ESR1"),
  list("CORE_MITO", CORE_MITO,
       "axis: core (PGC1a) mito",
       "PGC1a axis = union(ESRRA,NRF1,GABPA) targets n MitoCarta | both",
       c("ESRRA", "NRF1", "GABPA")),
  list("ESRRA_MITO", intersect(tf_targets[["ESRRA"]], MITO),
       "component: PGC1a axis (ESRRA)",
       "ESRRA targets n MitoCarta (CORE component) | both", "ESRRA"),
  list("NRF1_MITO", intersect(tf_targets[["NRF1"]], MITO),
       "component: PGC1a axis (NRF1)",
       "NRF1 targets n MitoCarta (CORE component) | both", "NRF1"),
  list("GABPA_MITO", intersect(tf_targets[["GABPA"]], MITO),
       "component: PGC1a axis (GABPA)",
       "GABPA targets n MitoCarta (CORE component) | both", "GABPA"),
  list("E2F1_MITO", intersect(.t_e2f1, MITO),
       "component: proliferation control (E2F1)",
       "E2F1 targets n MitoCarta (proliferation-confounder control) | both",
       "E2F1"),
  list("MYC_SPECIFIC_MITO", setdiff(MYC_MITO, union(DEV_MITO, CORE_MITO)),
       "discrimination: MYC-specific (key)",
       paste0("MYC_MITO minus union(DEVELOPMENTAL_MITO, CORE_MITO) - ",
              "mito genes MYC reaches that neither the ER nor PGC1a axis ",
              "explains (key oncogenic-specific set) | both"),
       NULL),
  list("ESR1_NOT_CORE_MITO", setdiff(DEV_MITO, CORE_MITO),
       "discrimination: ER-not-core (discovery)",
       paste0("DEVELOPMENTAL_MITO minus CORE_MITO - ER-reachable mito genes ",
              "the PGC1a axis does not explain; a near-empty result is itself ",
              "evidence for the exclusivity model | both"),
       NULL),
  list("ESR1_AND_CORE_MITO", intersect(DEV_MITO, CORE_MITO),
       "discrimination: ER-and-core (canonical)",
       "DEVELOPMENTAL_MITO n CORE_MITO - canonical ER->PGC1a developmental route | both",
       NULL),
  list("MYC_AND_DEVELOPMENTAL_MITO", intersect(MYC_MITO, DEV_MITO),
       "discrimination: MYC-and-developmental",
       "MYC_MITO n DEVELOPMENTAL_MITO | both", NULL),
  list("MYC_AND_CORE_MITO", intersect(MYC_MITO, CORE_MITO),
       "discrimination: MYC-and-core (hijack)",
       paste0("MYC_MITO n CORE_MITO - PGC1a-axis mito genes also MYC-reachable ",
              "(oncogenic hijack of the core biogenesis program) | both"),
       NULL),
  list("MYC_DEV_CORE_TRIPLE", Reduce(intersect, list(MYC_MITO, DEV_MITO, CORE_MITO)),
       "discrimination: triple overlap",
       "MYC_MITO n DEVELOPMENTAL_MITO n CORE_MITO | both", NULL)
)

# =============================================================================
# Step 5: METABRIC integration (MYC_TARGETS n METABRIC bicluster)
# =============================================================================
# METABRIC sets are already mouse symbols. Intersect the full MYC target union
# with each mitochondrial-subtype bicluster signature.
.mb_bicluster <- grep("_BICLUSTER_", names(.mb), value = TRUE)
metabric_specs <- lapply(.mb_bicluster, function(mbn) {
  list(
    paste0("MYC_TARGETS_AND_", mbn),
    intersect(.t_myc, .mb[[mbn]]),
    "METABRIC integration: MYC targets n bicluster",
    paste0("MYC targets (DoRothEA u ChIP-Atlas u MSigDB) n ", mbn,
           " (METABRIC mitochondrial-subtype bicluster signature) | both"),
    "MYC"
  )
})

all_specs <- c(algebra_specs, metabric_specs)

# =============================================================================
# Step 6: apply size gate, build emitted tidy frame, and the QC support table
# =============================================================================
# Robust recomputation: per spec, size at support>=1 (all), >=2, >=3, plus how
# many member genes are MSigDB-only (the asymmetry carriers). Reported for ALL
# specs regardless of the >=15 gate.
support_rows <- purrr::map_dfr(all_specs, function(sp) {
  nm <- sp[[1]]; genes <- sort(unique(sp[[2]])); tfs <- sp[[5]]
  sup <- .annotate_support(genes, tfs = tfs)
  # MSigDB-only = supported by MSIGDB and no other generic source for this gene
  src_tbl <- if (is.null(tfs)) tf_gene_src else
    dplyr::filter(tf_gene_src, tf %in% tfs)
  per_gene_srcs <- src_tbl %>%
    dplyr::filter(gene %in% genes) %>%
    dplyr::group_by(gene) %>%
    dplyr::summarise(srcs = list(sort(unique(src))), .groups = "drop")
  msig_only <- per_gene_srcs %>%
    dplyr::filter(purrr::map_lgl(srcs, ~ identical(.x, "MSIGDB"))) %>%
    dplyr::pull(gene)
  tibble::tibble(
    set_name        = nm,
    size_all        = length(genes),
    size_support2   = sum(sup$source_support >= 2L),
    size_support3   = sum(sup$source_support >= 3L),
    n_msigdb_only   = length(msig_only),
    msigdb_only_genes = paste(sort(msig_only), collapse = ","),
    passes_gate     = length(genes) >= .int_min
  )
})

readr::write_csv(
  support_rows,
  here::here("outputs", "qc", "biogenesis_discrimination_support.csv")
)
message("08: wrote outputs/qc/biogenesis_discrimination_support.csv (",
        nrow(support_rows), " specs; ", sum(support_rows$passes_gate),
        " pass the size>=", .int_min, " gate)")

# Build tidy rows only for specs that pass the gate.
int_tidy_parts <- purrr::map(all_specs, function(sp) {
  genes <- sort(unique(sp[[2]]))
  if (length(genes) < .int_min) return(NULL)
  sr <- support_rows[support_rows$set_name == sp[[1]], ]
  notes <- paste0("source_support: all=", sr$size_all,
                  ", >=2=", sr$size_support2, ", >=3=", sr$size_support3,
                  "; msigdb_only=", sr$n_msigdb_only)
  .make_set(sp[[1]], genes, sp[[3]], sp[[4]], tfs = sp[[5]], notes = notes)
})
int_tidy_parts <- purrr::compact(int_tidy_parts)

# =============================================================================
# Final assembly + save
# =============================================================================
intersection_tidy <- dplyr::bind_rows(int_tidy_parts)
saveRDS(intersection_tidy, here::here("results", "intersection_tidy.rds"))

intersection_sets <- tidy_to_setlist(intersection_tidy)
saveRDS(intersection_sets, here::here("results", "intersection_sets.rds"))

intersection_sets_provenance <- intersection_tidy_to_provenance(intersection_tidy)
saveRDS(intersection_sets_provenance,
        here::here("results", "intersection_sets_provenance.rds"))

message(sprintf(
  "08 complete: %d Category-7 intersection sets saved (gate size>=%d). %d specs dropped below gate (see QC).",
  length(intersection_sets), .int_min,
  sum(!support_rows$passes_gate)
))

# === interactive sanity checks (not executed by Rscript / source()) =========
if (FALSE) {
  # ---- emitted sets + sizes ------------------------------------------------
  cat("n emitted sets:", length(intersection_sets), "\n")
  sort(lengths(intersection_sets), decreasing = TRUE) %>% print()
  intersection_sets_provenance %>%
    dplyr::select(set_name, category, size_mouse, notes) %>%
    print(n = Inf)

  # ---- support / asymmetry audit -------------------------------------------
  sr <- readr::read_csv(
    here::here("outputs", "qc", "biogenesis_discrimination_support.csv"),
    show_col_types = FALSE)
  sr %>% print(n = Inf)
  # the MSigDB-only carriers should concentrate on MYC_* sets
  sr %>% dplyr::filter(n_msigdb_only > 0) %>%
    dplyr::select(set_name, size_all, size_support2, n_msigdb_only) %>% print()
  # dropped specs (size < 15) - the discovery evidence
  sr %>% dplyr::filter(!passes_gate) %>% print()

  # ---- biology spot-checks --------------------------------------------------
  # MYC_SPECIFIC_MITO should exclude anything in CORE/DEV
  cat("MYC_SPECIFIC_MITO disjoint from CORE_MITO? (expect TRUE):",
      length(intersect(intersection_sets[["MYC_SPECIFIC_MITO"]],
                       intersection_sets[["CORE_MITO"]])) == 0, "\n")
  # CORE_MITO should contain canonical OXPHOS/biogenesis genes
  cat("CORE_MITO has Ndufa/Atp5 members:",
      any(grepl("^Nduf|^Atp5", intersection_sets[["CORE_MITO"]])), "\n")
  # no NA/empty genes anywhere
  cat("any NA/empty genes:",
      any(is.na(intersection_tidy$gene) | intersection_tidy$gene == ""), "\n")
  # source_support is bounded 1-3 for emitted genes
  cat("source_support range:",
      paste(range(intersection_tidy$source_support), collapse = "-"), "\n")
}
