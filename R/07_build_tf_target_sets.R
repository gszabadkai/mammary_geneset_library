# R/07_build_tf_target_sets.R
# =============================================================================
# Build the TF target panel (Category_Primary = "TF_targets") that feeds the
# Category-7 oncogenic-vs-developmental mitochondrial set algebra in
# 08_build_intersection_sets.R.
#
# THREE LANES, built one at a time with a STOP-and-review after each
# (PLAN.md action point 9, user decisions 2026-06-18):
#   Lane 1  generic regulon lane (fgsea)  - DoRothEA mouse (A/B/C)
#                                           + MSigDB C3:TFT + ChIP-Atlas
#   Lane 2  Gray-context CHEA lane (gsva) - Gray Suppl3/Suppl5 + mito-overlap search
#   Lane 3  Chung Suppl2 roster expansion (fgsea) - DoRothEA regulons for the
#                                           148 chromVAR TFs, tagged by state
#
# Every reader returns the SAME tidy schema used by 06:
#   set_name, gene, logFC, padj, source, stage, method, category, description, notes
# (notes carries e.g. DoRothEA confidence; logFC/padj NA where no DE stats.)
#
# Outputs (written only once all three lanes exist):
#   results/tf_target_tidy.rds            - bound tidy frame
#   results/tf_target_sets.rds            - named list, set_name -> mouse symbols
#   results/tf_target_sets_provenance.rds - one row per set
#   outputs/qc/gray_chea_mito_tf_shortlist.csv   (Lane 2 artifact)
#   outputs/qc/chung_tf_no_regulon.csv           (Lane 3 artifact)
#   data/raw/chipatlas/<TF>.1.tsv         - committed inputs (Lane 1); fetched only
#                                           with options(mgsl.chipatlas_download = TRUE)
#
# DoRothEA / ChIP-Atlas / C3:TFT are all mouse symbols already -> the generic
# lane needs NO ortholog mapping. The Gray CHEA Overlapping_Genes are uppercase
# human-style symbols -> Lane 2 calls human_to_mouse() from 03.
# =============================================================================

source(here::here("R", "00_setup_packages.R"))
source(here::here("R", "03_ortholog_utilities.R"))

# Project-wide tags for every set built here
.tf_tier <- "tf_regulon"
.tf_catP <- "TF_targets"

# =============================================================================
# Helpers: tidy frame -> set list + provenance
# =============================================================================

# Canonical set object: named list of sorted-unique mouse symbols. Identical to
# 06's helper (category-agnostic), redefined here so 07 stands alone.
tidy_to_setlist <- function(tidy) {
  stopifnot(all(c("set_name", "gene") %in% names(tidy)))
  sl <- split(tidy$gene, tidy$set_name)
  lapply(sl, function(g) {
    g <- g[!is.na(g) & g != ""]
    sort(unique(g))
  })
}

# Provenance tibble (one row per set). Differs from 06's only in the tier /
# category_primary tags and in carrying a per-set `notes` column from the tidy
# frame (06 hardcodes notes = NA).
tf_tidy_to_provenance <- function(tidy) {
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
      tier             = .tf_tier,
      category_primary = .tf_catP
    ) %>%
    dplyr::select(
      set_name, source, tier, category_primary, category,
      method, stage, description, size_mouse, notes
    )
}

# Accumulator: each lane appends its tidy tibble(s) here; bound at the end.
tf_tidy_parts <- list()

# =============================================================================
# Roster (generic lane). tf_token is the uppercase set-name token; mouse_symbol
# is the MGI symbol used by DoRothEA and ChIP-Atlas; msigdb_gs lists the C3:TFT
# legacy-motif gs_name(s) to union (NA where MSigDB has no motif set for the TF).
# PPARGC1A has no DoRothEA regulon (coactivator). v1.0 attempted a ChIP-Atlas pull
# for it, which returned 404 on 2026-06-18, so v1.0 has no TFT_PPARGC1A_CHIPATLAS.
# ChIP-Atlas serves Ppargc1a now, but data/raw/chipatlas/ holds no Ppargc1a file
# and the lane does not download (see fetch_chipatlas_targets), so the set stays
# absent until a content release. The PGC1a-axis union is assembled in 08.
# =============================================================================
tf_roster <- tibble::tribble(
  ~tf_token, ~mouse_symbol, ~msigdb_gs,
  "MYC",     "Myc",         c("MYC_Q2", "CACGTG_MYC_Q2"),
  "E2F1",    "E2f1",        NA_character_,
  "ESR1",    "Esr1",        NA_character_,
  "ESRRA",   "Esrra",       NA_character_,
  "NRF1",    "Nrf1",        c("NRF1_Q6", "RCGCANGCGY_NRF1_Q6"),
  "GABPA",   "Gabpa",       NA_character_,
  "PPARGC1A","Ppargc1a",    NA_character_
)

# =============================================================================
# LANE 1 - generic regulon lane (fgsea)
# =============================================================================

# --- 1a. DoRothEA mouse regulon (confidence A/B/C) ---------------------------
# dorothea_mm: tf, confidence (A-E), target, mor (mode of regulation, +/-1).
# A/B/C chosen so ESRRA/GABPA/NRF1 (mouse: C-only) yield non-empty regulons for
# the Category-7 PGC1a axis. Confidence mix recorded in notes/description.
read_dorothea_regulons <- function(roster, conf = c("A", "B", "C")) {
  utils::data(list = "dorothea_mm", package = "dorothea", envir = environment())
  reg <- get("dorothea_mm")

  reg %>%
    dplyr::filter(confidence %in% conf, tf %in% roster$mouse_symbol) %>%
    dplyr::inner_join(
      roster %>% dplyr::select(tf = mouse_symbol, tf_token),
      by = "tf"
    ) %>%
    dplyr::group_by(tf_token) %>%
    dplyr::mutate(
      .conf_mix = paste(sort(unique(confidence)), collapse = "/")
    ) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(
      set_name    = paste0("TFT_", tf_token, "_DOROTHEA_ABC"),
      gene        = target,
      logFC       = as.numeric(mor),   # signed mode-of-regulation (optional use)
      padj        = NA_real_,
      source      = "DOROTHEA",
      stage       = "generic",
      method      = "fgsea",
      category    = "regulon: DoRothEA A/B/C",
      description = paste0(
        "DoRothEA mouse regulon (dorothea_mm), confidence ", .conf_mix,
        " | TF ", tf_token, " | fgsea"),
      notes       = paste0("dorothea_confidence=", .conf_mix)
    )
}

# --- 1b. MSigDB C3:TFT legacy-motif sets -------------------------------------
# Union the listed legacy-motif gs_name(s) per TF (mouse symbols already).
read_msigdb_tft <- function(roster, msigdb) {
  ros <- roster %>%
    dplyr::filter(!purrr::map_lgl(msigdb_gs, ~ all(is.na(.x)))) %>%
    tidyr::unnest_longer(msigdb_gs) %>%
    dplyr::select(tf_token, msigdb_gs)   # drop the TF's own mouse_symbol to
                                         # avoid a name clash with msigdb's
                                         # mouse_symbol (= target gene)

  if (nrow(ros) == 0) return(NULL)

  missing <- setdiff(ros$msigdb_gs, unique(msigdb$gs_name))
  if (length(missing) > 0) {
    warning("C3:TFT gs_name(s) absent from msigdb_sets.rds: ",
            paste(missing, collapse = ", "))
  }

  msigdb %>%
    dplyr::filter(gs_name %in% ros$msigdb_gs) %>%
    dplyr::inner_join(ros, by = c("gs_name" = "msigdb_gs")) %>%
    dplyr::group_by(tf_token) %>%
    dplyr::mutate(.gs_used = paste(sort(unique(gs_name)), collapse = " + ")) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(
      set_name    = paste0("TFT_", tf_token, "_MSIGDB"),
      gene        = mouse_symbol,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "MSIGDB",
      stage       = "generic",
      method      = "fgsea",
      category    = "regulon: MSigDB C3:TFT (legacy)",
      description = paste0(
        "MSigDB C3:TFT legacy-motif union | ", .gs_used, " | fgsea"),
      notes       = NA_character_
    )
}

# --- 1c. ChIP-Atlas target genes (mm10, +-1 kb) ------------------------------
# Per-TF target-gene table averaged across all ChIP-seq experiments. Columns:
# Target_genes (mouse symbol), <TF>|Average (mean MACS2 score), then per-SRX
# columns. We keep col 1 + col 2, drop score 0, take the top-N by score.
.chipatlas_dir <- here::here("data", "raw", "chipatlas")

fetch_chipatlas_targets <- function(mouse_symbol, genome = "mm10",
                                     distance = 1L, dest_dir = .chipatlas_dir) {
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(dest_dir, paste0(mouse_symbol, ".", distance, ".tsv"))
  if (file.exists(dest) && file.info(dest)$size > 0) {
    message("  ChIP-Atlas cache hit: ", basename(dest))
    return(dest)
  }
  # Reproducibility pin (v1.0.1): the six TSVs used by v1.0 are committed under
  # data/raw/chipatlas/. ChIP-Atlas updates its tables in place (Myc, Esrra and
  # Gabpa changed after 2026-06-18), so a build never downloads unless asked to.
  # A missing file is skipped, as v1.0 skipped Ppargc1a (HTTP 404 at the time).
  if (!isTRUE(getOption("mgsl.chipatlas_download", FALSE))) {
    warning("ChIP-Atlas file not present, set skipped (no download; set ",
            "options(mgsl.chipatlas_download = TRUE) to fetch the current ",
            "release): ", basename(dest))
    return(NA_character_)
  }
  url <- sprintf("https://chip-atlas.dbcls.jp/data/%s/target/%s.%d.tsv",
                 genome, mouse_symbol, distance)
  ok <- tryCatch({
    utils::download.file(url, dest, mode = "wb", quiet = TRUE)
    file.exists(dest) && file.info(dest)$size > 0
  }, error = function(e) FALSE)
  if (!ok) {
    if (file.exists(dest)) unlink(dest)
    warning("ChIP-Atlas fetch failed for ", mouse_symbol, " (", url, ")")
    return(NA_character_)
  }
  message("  ChIP-Atlas downloaded: ", basename(dest))
  dest
}

read_chipatlas_targets <- function(roster, genome = "mm10", distance = 1L,
                                   top_n = 500L) {
  purrr::pmap_dfr(
    list(roster$tf_token, roster$mouse_symbol),
    function(tf_token, mouse_symbol) {
      path <- fetch_chipatlas_targets(mouse_symbol, genome, distance)
      if (is.na(path)) return(NULL)
      raw <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE)
      if (ncol(raw) < 2 || nrow(raw) == 0) return(NULL)
      df <- raw %>%
        dplyr::select(gene = 1, score = 2) %>%
        dplyr::mutate(score = suppressWarnings(as.numeric(score))) %>%
        dplyr::filter(!is.na(gene), gene != "", !is.na(score), score > 0) %>%
        dplyr::arrange(dplyr::desc(score)) %>%
        dplyr::slice_head(n = top_n)
      if (nrow(df) == 0) return(NULL)
      tibble::tibble(
        set_name    = paste0("TFT_", tf_token, "_CHIPATLAS"),
        gene        = df$gene,
        logFC       = NA_real_,
        padj        = NA_real_,
        source      = "CHIPATLAS",
        stage       = "generic",
        method      = "fgsea",
        category    = "regulon: ChIP-Atlas",
        description = paste0(
          "ChIP-Atlas ", genome, " target genes, TSS+-", distance,
          "kb, top ", top_n, " by mean binding score | TF ", tf_token,
          " | fgsea"),
        notes       = paste0("chipatlas_", genome, "_", distance, "kb_top", top_n)
      )
    }
  )
}

# --- Build Lane 1 ------------------------------------------------------------
.msigdb_path <- here::here("results", "msigdb_sets.rds")
if (!file.exists(.msigdb_path)) {
  stop(".msigdb_path not found: ", .msigdb_path,
       " - run R/01_pull_msigdb.R first")
}
.msigdb <- readRDS(.msigdb_path)

tf_tidy_parts[["dorothea"]]  <- read_dorothea_regulons(tf_roster)
tf_tidy_parts[["msigdb_tft"]] <- read_msigdb_tft(tf_roster, .msigdb)
tf_tidy_parts[["chipatlas"]] <- read_chipatlas_targets(tf_roster)

# =============================================================================
# LANE 2 - Gray-context CHEA lane (gsva)
# =============================================================================
# Gray Suppl3 (adult major-type HE/LE) + Suppl5 (pubertal TEB/Duct) each ship a
# CHEA3 upstream-regulator ranking (250 TFs/sheet) with an Overlapping_Genes
# program (uppercase human-style symbols -> human_to_mouse). For each chosen TF
# we emit TFT_<TF>_GRAY_<CONTEXT> = its overlapping-gene program in mouse (gsva,
# kept whole). CONTEXT follows the project's Gray vocabulary (hi/lo -> HE/LE).
# We ALSO run the Decision-5 mito-overlap search across ALL CHEA TFs and write a
# shortlist CSV (no per-aspect cap).

.gray_s3 <- here::here("data", "raw", "mammary_dev_atlases",
                       "Gray-et-al_2023_Suppl3.xlsx")
.gray_s5 <- here::here("data", "raw", "mammary_dev_atlases",
                       "Gray-et-al_2023_Suppl5.xlsx")
.atlas_hint <- paste0(
  "\nThis supplement is not distributed with this repository. ",
  "data/raw/README.md says where to obtain it; check it with ",
  "`Rscript data/check_inputs.R`.")
for (.p in c(.gray_s3, .gray_s5)) {
  if (!file.exists(.p)) stop("Gray CHEA workbook not found: ", .p, .atlas_hint)
}

gray_chea_manifest <- tibble::tribble(
  ~file,    ~sheet,         ~context,
  .gray_s3, "APhi_CHEA",    "AP_HE",
  .gray_s3, "APlo_CHEA",    "AP_LE",
  .gray_s3, "HShi_CHEA",    "HS_HE",
  .gray_s3, "HSlo_CHEA",    "HS_LE",
  .gray_s3, "BAhi_CHEA",    "BA_HE",
  .gray_s3, "BAlo_CHEA",    "BA_LE",
  .gray_s5, "AP_TEB_CHEA",  "AP_TEB",
  .gray_s5, "AP_Duct_CHEA", "AP_DUCT",
  .gray_s5, "HS_TEB_CHEA",  "HS_TEB",
  .gray_s5, "HS_Duct_CHEA", "HS_DUCT",
  .gray_s5, "BA_TEB_CHEA",  "BA_TEB",
  .gray_s5, "BA_Duct_CHEA", "BA_DUCT"
)

.tf_slug <- function(x) toupper(gsub("[^A-Za-z0-9]+", "_", x))

# Read all 12 sheets; explode Overlapping_Genes to one human gene per row.
read_gray_chea_long <- function(manifest) {
  purrr::pmap_dfr(manifest, function(file, sheet, context) {
    readxl::read_excel(file, sheet = sheet) %>%
      dplyr::transmute(
        context = context,
        tf_raw  = TF,
        rank    = as.integer(Rank),
        score   = as.numeric(Score),
        overlap = Overlapping_Genes
      )
  }) %>%
    tidyr::separate_longer_delim(overlap, delim = ",") %>%
    dplyr::mutate(human = stringr::str_trim(overlap)) %>%
    dplyr::filter(!is.na(human), human != "") %>%
    dplyr::select(-overlap)
}

gray_long <- read_gray_chea_long(gray_chea_manifest)

# Map the union of all overlapping human genes to mouse ONCE (single QC append,
# expand one-to-many), then reuse for both the set lane and the mito search.
gray_hmap <- human_to_mouse(
  unique(gray_long$human),
  set_name = "gray_chea_overlap_universe",
  expand_one_to_many = TRUE
) %>%
  dplyr::select(human = human_symbol, mouse = mouse_symbol)

gray_mouse <- gray_long %>%
  dplyr::inner_join(gray_hmap, by = "human", relationship = "many-to-many")

# --- 2a. TFT_<TF>_GRAY_<CONTEXT> sets (roster + top-N per sheet) -------------
gray_roster <- c("MYC", "E2F1", "ESR1", "ESRRA", "NRF1", "GABPA")
gray_top_n  <- 10L   # confirm at the stop

tf_tidy_parts[["gray_chea"]] <- gray_mouse %>%
  dplyr::mutate(tf_token = .tf_slug(tf_raw)) %>%
  dplyr::filter(tf_token %in% gray_roster | rank <= gray_top_n) %>%
  dplyr::transmute(
    set_name    = paste0("TFT_", tf_token, "_GRAY_", context),
    gene        = mouse,
    logFC       = NA_real_,
    padj        = NA_real_,
    source      = "GRAY_CHEA",
    stage       = context,
    method      = "gsva",
    category    = paste0("Gray CHEA: ", context),
    description = paste0(
      "Gray-Brugge CHEA3 upstream-regulator overlapping-gene program | context ",
      context, " | CHEA rank ", rank, " score ", round(score, 2),
      " | Overlapping_Genes human->mouse | gsva"),
    notes       = NA_character_
  )

# --- 2b. Decision-5 Gray-CHEA mito-overlap search (all TFs) -----------------
# For every (TF, context) row: intersect its mouse-mapped overlapping genes with
# full MitoCarta and annotate by sub-pathway; hypergeometric enrichment vs the
# ortholog-mappable mouse universe. Artifact only (no gene sets emitted here).
.mc_path <- here::here("results", "mitocarta_sets.rds")
if (!file.exists(.mc_path)) {
  stop(".mc_path not found: ", .mc_path, " - run R/02_load_mitocarta.R first")
}
.mc <- readRDS(.mc_path)

.mito_universe <- unique(.ortholog_table$external_gene_name)  # from 03
.mito_N        <- length(.mito_universe)
# Reproducibility pin (v1.0.1): v1.0 built this lane on the Sheet-4 pathway-
# annotated MitoCarta universe (1037 genes), because R/07 ran on 2026-06-18 01:31,
# before R/02 expanded MITOCARTA_ALL to the full 1140-gene inventory (commit
# 0359726). Sheet-4 universe = MITOCARTA_ALL minus MITOCARTA_UNASSIGNED. Moving
# this lane to 1140 changes the TFT_*_GRAY_*_MITO sets (218 -> 222) and is left
# for a content release. Category 7 (R/08) already uses the 1140 universe.
.mito_lane2_all <- setdiff(.mc[["MITOCARTA_ALL"]], .mc[["MITOCARTA_UNASSIGNED"]])
.mito_all      <- intersect(.mito_lane2_all, .mito_universe)
.mito_m        <- length(.mito_all)
.mito_oxphos   <- .mc[["MITOCARTA_OXPHOS"]]
.mito_ribo     <- .mc[["MITOCARTA_MITOCHONDRIAL_RIBOSOME"]]
.mito_apro     <- .mc[["MITOCARTA_APOPTOSIS_PRO"]]
.mito_aanti    <- .mc[["MITOCARTA_APOPTOSIS_ANTI"]]
.mito_named    <- Reduce(union, list(.mito_oxphos, .mito_ribo,
                                     .mito_apro, .mito_aanti))

gray_chea_mito_shortlist <- gray_mouse %>%
  dplyr::distinct(context, tf_raw, rank, score, mouse) %>%
  dplyr::group_by(TF = tf_raw, context, rank, score) %>%
  dplyr::summarise(
    k                = dplyr::n_distinct(mouse),
    n_mito_total     = dplyr::n_distinct(mouse[mouse %in% .mito_all]),
    n_oxphos         = dplyr::n_distinct(mouse[mouse %in% .mito_oxphos]),
    n_mitoribo       = dplyr::n_distinct(mouse[mouse %in% .mito_ribo]),
    n_apoptosis_pro  = dplyr::n_distinct(mouse[mouse %in% .mito_apro]),
    n_apoptosis_anti = dplyr::n_distinct(mouse[mouse %in% .mito_aanti]),
    n_metab_other    = dplyr::n_distinct(
      mouse[mouse %in% .mito_all & !(mouse %in% .mito_named)]),
    # Explicit pro/anti gene lists preserved for the Category-9 apoptotic-
    # sensitivity thread (these effectors are what shift the apoptotic set-point).
    apoptosis_pro_genes  = paste(sort(unique(mouse[mouse %in% .mito_apro])),
                                 collapse = ","),
    apoptosis_anti_genes = paste(sort(unique(mouse[mouse %in% .mito_aanti])),
                                 collapse = ","),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    frac        = ifelse(k > 0, n_mito_total / k, NA_real_),
    apop_balance = n_apoptosis_pro - n_apoptosis_anti,  # >0 pro-lean, <0 anti-lean
    hyperg_p    = stats::phyper(n_mito_total - 1L, .mito_m, .mito_N - .mito_m,
                                k, lower.tail = FALSE)
  ) %>%
  dplyr::filter(n_mito_total > 0) %>%
  # BH-FDR is taken across the rows with any mito overlap (the tested set).
  dplyr::mutate(bh_fdr = stats::p.adjust(hyperg_p, method = "BH")) %>%
  dplyr::arrange(bh_fdr, dplyr::desc(n_mito_total)) %>%
  dplyr::select(TF, context, n_mito_total, n_oxphos, n_mitoribo,
                n_apoptosis_pro, n_apoptosis_anti, apop_balance,
                apoptosis_pro_genes, apoptosis_anti_genes, n_metab_other,
                k, frac, hyperg_p, bh_fdr)

readr::write_csv(
  gray_chea_mito_shortlist,
  here::here("outputs", "qc", "gray_chea_mito_tf_shortlist.csv")
)
message("Lane 2: wrote outputs/qc/gray_chea_mito_tf_shortlist.csv (",
        nrow(gray_chea_mito_shortlist), " TF x context rows with mito overlap)")

# --- 2c. Promote significant mito-overlap rows to descriptive gsva sets ------
# Decision-5: ANY CHEA TF (not just the roster) whose context program is
# significantly mito-enriched becomes a set, members = its mito-overlap genes.
# User gate (2026-06-18): BH FDR < 0.01 AND >= 15 mito genes.
.gray_mito_fdr <- 0.01
.gray_mito_min <- 15L

gray_mito_pass <- gray_chea_mito_shortlist %>%
  dplyr::filter(bh_fdr < .gray_mito_fdr, n_mito_total >= .gray_mito_min) %>%
  dplyr::transmute(tf_raw = TF, context, n_mito_total, bh_fdr)

tf_tidy_parts[["gray_chea_mito"]] <- gray_mouse %>%
  dplyr::filter(mouse %in% .mito_all) %>%
  dplyr::distinct(context, tf_raw, mouse) %>%
  dplyr::inner_join(gray_mito_pass, by = c("tf_raw", "context")) %>%
  dplyr::mutate(tf_token = .tf_slug(tf_raw)) %>%
  dplyr::transmute(
    set_name    = paste0("TFT_", tf_token, "_GRAY_", context, "_MITO"),
    gene        = mouse,
    logFC       = NA_real_,
    padj        = NA_real_,
    source      = "GRAY_CHEA_MITO",
    stage       = context,
    method      = "gsva",
    category    = paste0("Gray CHEA mito-overlap: ", context),
    description = paste0(
      "Gray-Brugge CHEA TF program intersected with MitoCarta ",
      "(Decision-5 mito-overlap) | context ", context, " | ", n_mito_total,
      " mito genes | BH FDR ", signif(bh_fdr, 3), " | gsva"),
    notes       = paste0("gray_chea_mito: BH_FDR<", .gray_mito_fdr,
                         " & n_mito>=", .gray_mito_min)
  )

message("Lane 2: promoted ",
        dplyr::n_distinct(tf_tidy_parts[["gray_chea_mito"]]$set_name),
        " TFT_*_GRAY_*_MITO sets (BH FDR<", .gray_mito_fdr,
        ", n_mito>=", .gray_mito_min, ")")

# =============================================================================
# LANE 3 - Chung Suppl2 roster expansion (fgsea)
# =============================================================================
# Chung et al. 2019 Suppl2 = 148 chromVAR "predictive TF" identities in 8
# mammary-state clusters (TF activities from scATAC, NOT target gene sets). User
# decision (2026-06-18): expand the roster - for each Chung TF that has a mouse
# DoRothEA A/B/C regulon, emit TFT_<TF>_CHUNG (members = the regulon targets),
# tagged by its Chung state cluster. TFs without a regulon, and the full
# annotation, are written to a QC table. Lane-1 roster TFs (e.g. Esr1) are
# skipped here - they already have a canonical generic-lane regulon set.

.chung_s2 <- here::here("data", "raw", "mammary_dev_atlases",
                        "Chung-et-al_2019_Suppl2.xlsx")
if (!file.exists(.chung_s2)) {
  stop("Chung Suppl2 workbook not found: ", .chung_s2, .atlas_hint)
}

# Header is on row 2 (row 1 is the table title). Col 1 (unnamed) is the TF.
read_chung_suppl2 <- function(path) {
  d <- readxl::read_excel(path, skip = 1)
  names(d)[1:3] <- c("tf", "cluster", "annotation")
  d %>%
    dplyr::select(tf, cluster, annotation) %>%
    dplyr::filter(!is.na(tf), tf != "") %>%
    dplyr::mutate(
      tf         = stringr::str_trim(tf),
      cluster    = as.integer(cluster),
      annotation = stringr::str_trim(annotation)
    )
}

chung_tf <- read_chung_suppl2(.chung_s2)

# DoRothEA mouse regulon (A/B/C), loaded once for the Chung lane.
utils::data(list = "dorothea_mm", package = "dorothea", envir = environment())
.dorothea_abc <- get("dorothea_mm") %>%
  dplyr::filter(confidence %in% c("A", "B", "C"))

.chung_roster_skip <- tf_roster$mouse_symbol   # already covered by Lane 1

tf_tidy_parts[["chung"]] <- chung_tf %>%
  dplyr::filter(!(tf %in% .chung_roster_skip)) %>%
  dplyr::inner_join(.dorothea_abc, by = "tf") %>%
  dplyr::group_by(tf, cluster, annotation) %>%
  dplyr::mutate(.conf_mix = paste(sort(unique(confidence)), collapse = "/")) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(
    set_name    = paste0("TFT_", .tf_slug(tf), "_CHUNG"),
    gene        = target,
    logFC       = as.numeric(mor),
    padj        = NA_real_,
    source      = "DOROTHEA+CHUNG",
    stage       = "developmental",
    method      = "fgsea",
    category    = paste0("Chung chromVAR: ", annotation,
                         " (cluster ", cluster, ")"),
    description = paste0(
      "Chung 2019 chromVAR predictive TF (", annotation, ", cluster ", cluster,
      ") | DoRothEA mouse regulon conf ", .conf_mix, " | fgsea"),
    notes       = paste0("chung_cluster=", cluster,
                         "; dorothea_confidence=", .conf_mix)
  )

# Full Chung TF annotation table (supersedes the no-regulon-only shortlist:
# has_dorothea_regulon == FALSE rows ARE the no-regulon list).
chung_tf_annotation <- chung_tf %>%
  dplyr::left_join(
    dplyr::count(.dorothea_abc, tf, name = "n_targets"), by = "tf") %>%
  dplyr::mutate(
    n_targets            = dplyr::coalesce(n_targets, 0L),
    has_dorothea_regulon = n_targets > 0L,
    in_lane1_roster      = tf %in% .chung_roster_skip,
    set_emitted          = has_dorothea_regulon & !in_lane1_roster,
    set_name             = ifelse(set_emitted,
                                  paste0("TFT_", .tf_slug(tf), "_CHUNG"),
                                  NA_character_)
  ) %>%
  dplyr::arrange(cluster, dplyr::desc(has_dorothea_regulon), tf)

readr::write_csv(
  chung_tf_annotation,
  here::here("outputs", "qc", "chung_tf_annotation.csv")
)
message("Lane 3: emitted ",
        dplyr::n_distinct(tf_tidy_parts[["chung"]]$set_name),
        " TFT_*_CHUNG sets; wrote outputs/qc/chung_tf_annotation.csv (",
        nrow(chung_tf_annotation), " TFs, ",
        sum(!chung_tf_annotation$has_dorothea_regulon), " without a regulon)")

# =============================================================================
# Final assembly + save
# =============================================================================
tf_target_tidy <- dplyr::bind_rows(tf_tidy_parts)
saveRDS(tf_target_tidy, here::here("results", "tf_target_tidy.rds"))

tf_target_sets <- tidy_to_setlist(tf_target_tidy)
saveRDS(tf_target_sets, here::here("results", "tf_target_sets.rds"))

tf_target_sets_provenance <- tf_tidy_to_provenance(tf_target_tidy)
saveRDS(tf_target_sets_provenance,
        here::here("results", "tf_target_sets_provenance.rds"))

message(sprintf(
  "07 complete: %d TF target sets saved (DoRothEA %d, MSigDB %d, ChIP-Atlas %d, Gray %d, Gray-MITO %d, Chung %d)",
  length(tf_target_sets),
  dplyr::n_distinct(tf_tidy_parts[["dorothea"]]$set_name),
  dplyr::n_distinct(tf_tidy_parts[["msigdb_tft"]]$set_name),
  dplyr::n_distinct(tf_tidy_parts[["chipatlas"]]$set_name),
  dplyr::n_distinct(tf_tidy_parts[["gray_chea"]]$set_name),
  dplyr::n_distinct(tf_tidy_parts[["gray_chea_mito"]]$set_name),
  dplyr::n_distinct(tf_tidy_parts[["chung"]]$set_name)
))

# === interactive sanity checks (not executed by Rscript / source()) =========
if (FALSE) {
  # ---- Lane 1 review: generic regulon lane ---------------------------------
  l1 <- dplyr::bind_rows(
    tf_tidy_parts[["dorothea"]],
    tf_tidy_parts[["msigdb_tft"]],
    tf_tidy_parts[["chipatlas"]]
  )
  dplyr::count(l1, source, set_name) %>% print(n = Inf)

  l1_sets <- tidy_to_setlist(l1)
  cat("n Lane-1 sets:", length(l1_sets), "\n")
  sort(lengths(l1_sets)) %>% print()

  # Provenance rows
  tf_tidy_to_provenance(l1) %>% print(n = Inf)

  # Roster coverage: every roster TF should have a DoRothEA set except PPARGC1A
  do_tokens <- unique(tf_tidy_parts[["dorothea"]]$set_name)
  cat("DoRothEA sets:\n"); print(do_tokens)
  cat("PPARGC1A in DoRothEA? (expect FALSE):",
      any(grepl("PPARGC1A", do_tokens)), "\n")

  # Spot-check membership. ChIP-Atlas assigns a nonzero averaged score to nearly
  # the whole genome (~15.6k genes at +-1kb), so the set is the top-500 by score,
  # NOT a binding cutoff. Ncl (rank 4) / Npm1 (rank 57) are canonical MYC targets
  # inside top 500 -> TRUE; Cdk4 is a real but lower-ranked target (rank ~1048)
  # -> correctly FALSE at top 500.
  cat("Ncl in MYC ChIP-Atlas? (expect TRUE):",
      "Ncl" %in% l1_sets[["TFT_MYC_CHIPATLAS"]], "\n")
  cat("Cdk4 in MYC ChIP-Atlas? (expect FALSE at top500; rank ~1048):",
      "Cdk4" %in% l1_sets[["TFT_MYC_CHIPATLAS"]], "\n")
  cat("Esrra DoRothEA non-empty?:",
      length(l1_sets[["TFT_ESRRA_DOROTHEA_ABC"]]) > 0, "\n")
  cat("any NA/empty genes:", any(is.na(l1$gene) | l1$gene == ""), "\n")

  # ChIP-Atlas cache inventory
  list.files(.chipatlas_dir)

  # ---- Lane 2 review: Gray-context CHEA lane -------------------------------
  l2 <- tf_tidy_parts[["gray_chea"]]
  cat("n Gray CHEA sets:", dplyr::n_distinct(l2$set_name), "\n")
  dplyr::count(l2, context) %>% print()                    # sets per context
  l2_sets <- tidy_to_setlist(l2)
  summary(lengths(l2_sets)) %>% print()                    # gsva: size-exempt
  cat("any NA/empty genes:", any(is.na(l2$gene) | l2$gene == ""), "\n")

  # roster TFs should appear across contexts (where CHEA ranked them)
  grep("TFT_ESR1_GRAY_|TFT_MYC_GRAY_|TFT_ESRRA_GRAY_",
       names(l2_sets), value = TRUE) %>% print()

  # ---- Lane 2 mito-overlap shortlist review --------------------------------
  msl <- readr::read_csv(
    here::here("outputs", "qc", "gray_chea_mito_tf_shortlist.csv"),
    show_col_types = FALSE)
  cat("shortlist rows:", nrow(msl), " distinct TFs:",
      dplyr::n_distinct(msl$TF), "\n")
  head(msl, 20) %>% print()
  # validation: PGC1a-axis TFs should surface with mito overlap somewhere
  msl %>% dplyr::filter(TF %in% c("ESRRA", "NRF1", "GABPA")) %>%
    dplyr::arrange(bh_fdr) %>% head(15) %>% print()

  # ---- Lane 2c review: promoted TFT_*_GRAY_*_MITO sets ---------------------
  l2m <- tf_tidy_parts[["gray_chea_mito"]]
  cat("n promoted mito sets:", dplyr::n_distinct(l2m$set_name),
      " distinct TFs:", dplyr::n_distinct(stringr::str_extract(
        l2m$set_name, "(?<=TFT_).+(?=_GRAY_)")), "\n")
  l2m_sets <- tidy_to_setlist(l2m)
  summary(lengths(l2m_sets)) %>% print()           # all >= 15 by the gate
  cat("min set size (expect >=15):", min(lengths(l2m_sets)), "\n")
  # roster + a couple of novel hits should be present
  grep("ESRRA|GABPA|MTERF3|MYC_GRAY_BA_LE_MITO", names(l2m_sets), value = TRUE) %>%
    print()

  # ---- Lane 3 review: Chung Suppl2 roster expansion ------------------------
  l3 <- tf_tidy_parts[["chung"]]
  cat("n Chung sets:", dplyr::n_distinct(l3$set_name), "\n")
  l3_sets <- tidy_to_setlist(l3)
  summary(lengths(l3_sets)) %>% print()
  cat("Chung sets below fgsea floor (<15, dropped at QC):",
      sum(lengths(l3_sets) < 15), "\n")
  ann <- readr::read_csv(here::here("outputs", "qc", "chung_tf_annotation.csv"),
                         show_col_types = FALSE)
  dplyr::count(ann, has_dorothea_regulon, set_emitted) %>% print()
  ann %>% dplyr::filter(set_emitted) %>% dplyr::count(annotation) %>% print()

  # ---- Final tally ---------------------------------------------------------
  cat("TOTAL tf_target_sets:", length(tf_target_sets), "\n")
  dplyr::count(tf_target_sets_provenance, source) %>% print()
  dplyr::count(tf_target_sets_provenance, method) %>% print()
  # size sanity: gsva sets size-exempt; fgsea regulons should mostly be 15-500
  tf_target_sets_provenance %>%
    dplyr::group_by(method) %>%
    dplyr::summarise(min = min(size_mouse), med = median(size_mouse),
                     max = max(size_mouse), n = dplyr::n()) %>% print()
}
