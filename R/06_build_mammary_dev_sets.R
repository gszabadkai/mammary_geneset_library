# R/06_build_mammary_dev_sets.R
# =============================================================================
# Build mammary developmental / cell-state MG_* gene sets from the staged
# atlas supplements in data/raw/mammary_dev_atlases/.
#
# WORKFLOW (PLAN.md v3, Decision 2 - strict one-file-at-a-time):
#   For each in-scope supplement file, in the manifest order below:
#     1. an inspection block (sheet names, dims, head) is run interactively
#        in Positron from the if (FALSE) sandbox at the foot of this script;
#     2. a bespoke reader function read_<source>_<suppl>() is then written,
#        emitting the tidy schema; the user runs it and reviews the emitted
#        sets before the next file is started.
#   Readers are NEVER batched. This file therefore grows reader-by-reader.
#
# Each reader returns a tidy tibble with columns:
#   set_name, gene, logFC, padj, source, stage, method, category, description
#   (logFC/padj are NA where the source ships no DE stats; category and
#    description are constant within a set and feed the provenance table.)
#
# Outputs (written only once all readers + consensus/signalling sets exist):
#   results/mammary_dev_tidy.rds            - bound tidy frame (keeps logFC/padj)
#   results/mammary_dev_sets.rds            - named list, set_name -> mouse symbols
#   results/mammary_dev_sets_provenance.rds - one row per set
#
# Atlas datasets are mouse symbols already -> NO human_to_mouse() here.
# Human-symbol export happens later in 14_export_gmts.R via mouse_to_human().
# GSVA is not needed by this script (it only builds membership lists).
# =============================================================================

source(here::here("R", "00_setup_packages.R"))

atlas_dir <- here::here("data", "raw", "mammary_dev_atlases")
if (!dir.exists(atlas_dir)) stop("atlas dir not found: ", atlas_dir)

# Project-wide tags for every set built here
.mgsl_tier <- "mammary_atlas"
.mgsl_catP <- "Mammary_development"

# Manifest of supplement files (documentation + build order).
# in_scope == TRUE files are processed here, one inspect->reader->review cycle
# each. Deferred files are handled by 07_build_tf_target_sets.R; "reference"
# files are not gene-set sources.
atlas_manifest <- tibble::tribble(
  ~order, ~file,                                ~source,      ~method,    ~in_scope, ~note,
  1L,  "Gray-et-al_2023_Suppl1.xlsx",           "GRAY",       "gsva",     TRUE,  "major-type BA/HS/AP",
  2L,  "Gray-et-al_2023_Suppl4.xlsx",           "GRAY",       "both",     TRUE,  "TEB vs ductal DE (signed UP/DN)",
  3L,  "Gray-et-al_2023_Suppl2.xlsx",           "GRAY",       "both",     TRUE,  "HE vs LE subtype DE, per-lineage sheets",
  4L,  "Pal-et-al_2017_Suppl3.xlsx",            "PAL2017",    "both",     TRUE,  "200 basal + 200 luminal",
  5L,  "Pal-et-al_2017_Suppl2.xlsx",            "PAL2017",    "both",     TRUE,  "timeline clusters I-VI",
  6L,  "Pal-et-al_2017_Suppl4.xlsx",            "PAL2017",    "both",     TRUE,  "adult vs pubertal clusters",
  7L,  "Saeki-et-al_2021_Suppl4.xlsx",          "SAEKI",      "both",     TRUE,  "integrated clusters C1-C6 markers",
  8L,  "Saeki-et-al_2021_Suppl6.xlsx",          "SAEKI",      "gsva",     TRUE,  "scGSVA Stem/Basal/Alv/Hor (_GSVA subtoken)",
  9L,  "Henry-et-al_2021_Suppl1.xlsx",          "HENRY",      "both",     TRUE,  "consensus lineage signatures",
  10L, "Henry-et-al_2021_Suppl2.xlsx",          "HENRY",      "both",     TRUE,  "mEC clusters",
  11L, "Henry-et-al_2021_Suppl5.xlsx",          "HENRY",      "both",     TRUE,  "mNEC clusters",
  12L, "Giraddi-et-al_2018_Suppl3.xlsx",        "GIRADDI",    "gsva",     TRUE,  "NMF fMaSC/balancer sigs",
  13L, "Scheele-et-al_2017_Suppl1.xlsx",        "SCHEELE",    "gsva",     TRUE,  "9 StemID pubertal clusters",
  14L, "Garcia-Sola-et-al_2021_Suppl1.xlsx",    "GARCIASOLA", "both",     TRUE,  "20 global clusters (hard)",
  15L, "Garcia-Sola-et-al_2021_Suppl2.xlsx",    "GARCIASOLA", "both",     TRUE,  "HS trajectory clusters (hard)",
  16L, "Garcia-Sola-et-al_2021_Suppl3.xlsx",    "GARCIASOLA", "both",     TRUE,  "Alv trajectory clusters (hard)",
  17L, "Chung-et-al_2019_Suppl3.xlsx",          "CHUNG",      "gsva",     TRUE,  "accessible gene sets -> _ATAC",
  18L, "Chung-et-al_2019_Suppl2.xlsx",          "CHUNG",      NA,         FALSE, "148 chromVAR predictive TFs (8 state clusters) -> deferred to script 07 TF panel (user 2026-06-16)",
  NA,  "Gray-et-al_2023_Suppl3.xlsx",           "GRAY",       NA,         FALSE, "CHEA TF lists -> script 07",
  NA,  "Gray-et-al_2023_Suppl5.xlsx",           "GRAY",       NA,         FALSE, "CHEA TF lists -> script 07",
  NA,  "Saeki-et-al_2021_Suppl5.xlsx",          "SAEKI",      NA,         FALSE, "enriched pathways, not gene sets - reference"
)

# Confirm every manifest file is actually present on disk.
.present <- list.files(atlas_dir, pattern = "\\.xlsx$")
.missing <- setdiff(atlas_manifest$file, .present)
if (length(.missing) > 0) {
  warning("manifest files not found in atlas dir: ",
          paste(.missing, collapse = ", "), "\n",
          "Twelve of the 21 supplements are not distributed with this ",
          "repository. data/raw/README.md says where to obtain each; check ",
          "them with `Rscript data/check_inputs.R`.")
}

# =============================================================================
# Helpers: tidy frame -> set list + provenance
# =============================================================================

# Convert an accumulated tidy frame to a named list of sorted-unique mouse
# symbols (the canonical set object used across the pipeline).
tidy_to_setlist <- function(tidy) {
  stopifnot(all(c("set_name", "gene") %in% names(tidy)))
  sl <- split(tidy$gene, tidy$set_name)
  lapply(sl, function(g) {
    g <- g[!is.na(g) & g != ""]
    sort(unique(g))
  })
}

# Build the provenance tibble (one row per set). The set-level columns
# (source, stage, method, category, description) are constant within a set.
tidy_to_provenance <- function(tidy) {
  tidy %>%
    dplyr::group_by(set_name) %>%
    dplyr::summarise(
      source      = dplyr::first(source),
      category    = dplyr::first(category),
      method      = dplyr::first(method),
      stage       = dplyr::first(stage),
      description = dplyr::first(description),
      size_mouse  = dplyr::n_distinct(gene[!is.na(gene) & gene != ""]),
      .groups     = "drop"
    ) %>%
    dplyr::mutate(
      tier             = .mgsl_tier,
      category_primary = .mgsl_catP,
      notes            = NA_character_
    ) %>%
    dplyr::select(
      set_name, source, tier, category_primary, category,
      method, stage, description, size_mouse, notes
    )
}

# Accumulator: each reader appends its tidy tibble here; bound at the end.
mammary_dev_tidy_parts <- list()

# =============================================================================
# Readers (added one file at a time - see workflow note above)
# =============================================================================

# --- File 1: Gray-et-al_2023_Suppl1.xlsx ------------------------------------
# Single sheet "Lineage_Signatures", 603 x 3: one gene-list column per major
# adult lineage (AP, HS, BA), NA-padded to the longest. Signature lists (no DE
# stats) -> method gsva. Names per Decision 6: MG_AP_GRAY, MG_HS_GRAY,
# MG_BASAL_GRAY. Collection name: "Gray-Brugge major type signature set".
read_gray_suppl1 <- function(path) {
  d <- suppressMessages(readxl::read_excel(
    path, sheet = "Lineage_Signatures", na = c("", "NA", "N/A")
  ))
  set_map <- c(AP = "MG_AP_GRAY", HS = "MG_HS_GRAY", BA = "MG_BASAL_GRAY")
  cat_map <- c(AP = "Alveolar progenitor", HS = "Hormone-sensing", BA = "Basal")
  purrr::imap_dfr(set_map, function(set_nm, col) {
    genes <- as.character(d[[col]])
    genes <- genes[!is.na(genes) & genes != ""]
    tibble::tibble(
      set_name    = set_nm,
      gene        = genes,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "GRAY",
      stage       = "adult",
      method      = "gsva",
      category    = cat_map[[col]],
      description = "Gray-Brugge major type signature set | Suppl1 | adult | gsva"
    )
  })
}

mammary_dev_tidy_parts[["gray_suppl1"]] <-
  read_gray_suppl1(file.path(atlas_dir, "Gray-et-al_2023_Suppl1.xlsx"))

# --- Gray signed per-lineage DE supplements (Files 2 and 3) -----------------
# Suppl4 (TEB vs ductal) and Suppl2 (HE vs LE) share an identical layout:
#   Gene_Name | Score | log2FC | Fold_Change | pvals | pvals_adj
# one sheet per lineage (AP/HS/BA), log2FC two-sided. A shared core builds
# signed UP/DN sets per lineage: drop NA, keep padj < fdr, then top-N by
# |Score| (the paper's own ranking metric; abs() is robust whether Score is
# signed). Note Gray pre-filters these tables at |log2FC| >= 1.
.read_gray_signed_de <- function(path, sheet_map, contrast, contrast_label,
                                 stage, collection,
                                 truncate_n = 150, fdr = 0.05) {
  purrr::imap_dfr(sheet_map, function(lin, sheet) {
    d <- suppressMessages(readxl::read_excel(
      path, sheet = sheet, na = c("", "NA", "N/A")
    )) %>%
      dplyr::transmute(
        gene  = as.character(Gene_Name),
        logFC = as.numeric(log2FC),
        padj  = as.numeric(pvals_adj),
        score = as.numeric(Score)
      ) %>%
      dplyr::filter(!is.na(gene), gene != "",
                    !is.na(logFC), !is.na(padj), padj < fdr)
    dirs <- list(UP = dplyr::filter(d, logFC > 0),
                 DN = dplyr::filter(d, logFC < 0))
    purrr::imap_dfr(dirs, function(dd, dir) {
      dd <- dd %>%
        dplyr::arrange(dplyr::desc(abs(score))) %>%
        dplyr::slice_head(n = truncate_n)
      if (nrow(dd) == 0) return(NULL)
      tibble::tibble(
        set_name    = paste0("MG_", contrast, "_", lin, "_GRAY_", dir),
        gene        = dd$gene,
        logFC       = dd$logFC,
        padj        = dd$padj,
        source      = "GRAY",
        stage       = stage,
        method      = "both",
        category    = paste0(contrast_label, " (", lin, ")"),
        description = collection
      )
    })
  })
}

# File 2: Suppl4 - TEB vs ductal (puberty). UP = up in TEB, DN = up in ductal.
read_gray_suppl4 <- function(path, truncate_n = 150, fdr = 0.05) {
  .read_gray_signed_de(
    path,
    sheet_map      = c(AP_TEBvsDuct = "AP", HS_TEBvsDuct = "HS",
                       BA_TEBvsDuct = "BA"),
    contrast       = "TEB_VS_DUCTAL",
    contrast_label = "TEB vs ductal",
    stage          = "puberty",
    collection     = "Gray-Brugge TEB vs Ductal signature sets | Suppl4 | puberty | both",
    truncate_n = truncate_n, fdr = fdr
  )
}

# File 3: Suppl2 - HE vs LE adult subtypes. UP = up in HE (hi), DN = up in LE (lo).
read_gray_suppl2 <- function(path, truncate_n = 150, fdr = 0.05) {
  .read_gray_signed_de(
    path,
    sheet_map      = c(AP_hivslo_Diff_Express = "AP",
                       HS_hivslo_Diff_Express = "HS",
                       BA_hivslo_Diff_Express = "BA"),
    contrast       = "HEVSLE",
    contrast_label = "HE vs LE",
    stage          = "adult",
    collection     = "Gray-Brugge lineage subtype signature set | Suppl2 | adult | both",
    truncate_n = truncate_n, fdr = fdr
  )
}

mammary_dev_tidy_parts[["gray_suppl4"]] <-
  read_gray_suppl4(file.path(atlas_dir, "Gray-et-al_2023_Suppl4.xlsx"))

mammary_dev_tidy_parts[["gray_suppl2"]] <-
  read_gray_suppl2(file.path(atlas_dir, "Gray-et-al_2023_Suppl2.xlsx"))

# --- Shared core: plain signature-column supplements ------------------------
# A sheet whose columns are each a gene list (NA-padded), no DE stats ->
# logFC/padj NA. Reused by several readers below.
.read_signature_columns <- function(path, sheet, col_map, cat_map,
                                     source, stage, method, collection) {
  d <- suppressMessages(readxl::read_excel(
    path, sheet = sheet, na = c("", "NA", "N/A")
  ))
  purrr::imap_dfr(col_map, function(set_nm, col) {
    genes <- as.character(d[[col]])
    genes <- genes[!is.na(genes) & genes != ""]
    tibble::tibble(
      set_name    = set_nm,
      gene        = genes,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = source,
      stage       = stage,
      method      = method,
      category    = cat_map[[col]],
      description = collection
    )
  })
}

# --- File 4: Pal-et-al_2017_Suppl3.xlsx -------------------------------------
# Use ONLY the "Gene lists" sheet (the "Basal"/"Luminal" sheets duplicate it).
# Two columns (Basal, Luminal), 200 genes each, mouse symbols, no DE stats.
# In-range (200) -> method fgsea, kept whole. Adult lineage signatures
# (vs Fu et al. 2017). Collection: "Pal-Visvader-2017 Basal-Luminal signature set".
read_pal2017_suppl3 <- function(path) {
  .read_signature_columns(
    path, sheet = "Gene lists",
    col_map = c(Basal = "MG_BASAL_PAL2017", Luminal = "MG_LUMINAL_PAL2017"),
    cat_map = c(Basal = "Basal", Luminal = "Luminal"),
    source = "PAL2017", stage = "adult", method = "both",
    collection = "Pal-Visvader-2017 Basal-Luminal signature set | Suppl3 | adult | both"
  )
}

mammary_dev_tidy_parts[["pal2017_suppl3"]] <-
  read_pal2017_suppl3(file.path(atlas_dir, "Pal-et-al_2017_Suppl3.xlsx"))

# --- File 5: Pal-et-al_2017_Suppl2.xlsx -------------------------------------
# Single sheet "Sheet1": a title cell ("Gene Clusters") then a row of cluster
# labels I-VI, then one gene-list column per cluster (NA-padded), mouse symbols,
# no DE stats. -> method fgsea, kept whole. The "163 top DE genes" transition
# signature. NOTE: small clusters (e.g. I ~8 genes) fall below 15 and will be
# dropped by the QC size filter in script 12. Stage per cluster is FUZZY (the
# resources-table mapping); kept in description only and overridable via
# stage_map. Collection: "Pal-Visvader 2017 all timeline cluster signatures".
read_pal2017_suppl2 <- function(
    path,
    stage_map = c(I = "embryonic", II = "embryonic", III = "embryonic/pubertal",
                  IV = "pubertal", V = "adult", VI = "adult/pregnancy")) {
  d <- suppressMessages(readxl::read_excel(
    path, sheet = "Sheet1", na = c("", "NA", "N/A")
  ))
  labels <- as.character(unlist(d[1, ], use.names = FALSE))  # cluster row I..VI
  body   <- d[-1, , drop = FALSE]                            # gene rows
  purrr::imap_dfr(stats::setNames(seq_along(labels), labels), function(j, lab) {
    genes <- as.character(body[[j]])
    genes <- genes[!is.na(genes) & genes != ""]
    if (length(genes) == 0) return(NULL)
    stg <- unname(stage_map[lab]); if (is.na(stg)) stg <- "unassigned"
    tibble::tibble(
      set_name    = paste0("MG_CLUSTER_", lab, "_PAL2017"),
      gene        = genes,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "PAL2017",
      stage       = stg,
      method      = "both",
      category    = paste0("Timeline cluster ", lab),
      description = paste0(
        "Pal-Visvader 2017 all timeline cluster signatures | Suppl2 | ",
        stg, " | both")
    )
  })
}

mammary_dev_tidy_parts[["pal2017_suppl2"]] <-
  read_pal2017_suppl2(file.path(atlas_dir, "Pal-et-al_2017_Suppl2.xlsx"))

# --- File 6: Pal-et-al_2017_Suppl4.xlsx -------------------------------------
# Single sheet "Sheet1": a leading all-NA "clusters" column then one gene-list
# column per cluster I-VII (headers are the labels), mouse symbols, no DE stats.
# -> method fgsea, kept whole (sizes 15-57, all >= 15). Naming
# MG_<CELLSTATE>_PAL2017_C<roman>: the _C<roman> subtoken (Decision 6) lets these
# cluster-derived sets coexist with Suppl3's MG_BASAL_PAL2017 / MG_LUMINAL_PAL2017
# and keeps the 3 basal clusters (IV/VI/VII) distinct. Cell-state and (fuzzy)
# stage from the resources table; stage in description only. These are
# descriptive - the consensus vote uses Suppl3's canonical sets, not these.
# Collection: "Pal-Visvader-2017 Adult-Pubertal clusters signature set".
read_pal2017_suppl4 <- function(
    path,
    state_map = c(I = "LUMINAL", II = "LUMINAL", III = "LP", IV = "BASAL",
                  V = "MIXED", VI = "BASAL", VII = "BASAL"),
    stage_map = c(I = "pubertal", II = "adult", III = "pubertal", IV = "adult",
                  V = "pubertal", VI = "pubertal", VII = "adult"),
    cat_map   = c(I = "Luminal (Luminal1)", II = "Luminal (Luminal2)",
                  III = "Luminal progenitor (CD55+)", IV = "Basal",
                  V = "Mixed-lineage", VI = "Basal", VII = "Basal")) {
  d <- suppressMessages(readxl::read_excel(
    path, sheet = "Sheet1", na = c("", "NA", "N/A")
  ))
  keep <- vapply(d, function(x) any(!is.na(x)), logical(1))  # drop all-NA cols
  d <- d[, keep, drop = FALSE]
  purrr::map_dfr(colnames(d), function(cl) {
    genes <- as.character(d[[cl]])
    genes <- genes[!is.na(genes) & genes != ""]
    if (length(genes) == 0) return(NULL)
    stg <- unname(stage_map[cl])
    tibble::tibble(
      set_name    = paste0("MG_", unname(state_map[cl]), "_PAL2017_C", cl),
      gene        = genes,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "PAL2017",
      stage       = stg,
      method      = "both",
      category    = unname(cat_map[cl]),
      description = paste0(
        "Pal-Visvader-2017 Adult-Pubertal clusters signature set | Suppl4 | ",
        stg, " | both")
    )
  })
}

mammary_dev_tidy_parts[["pal2017_suppl4"]] <-
  read_pal2017_suppl4(file.path(atlas_dir, "Pal-et-al_2017_Suppl4.xlsx"))

# --- File 7: Saeki-et-al_2021_Suppl4.xlsx -----------------------------------
# Single sheet "Supplementary Data 4": six horizontal blocks (C1-C6), each 5
# cols wide (Gene | avg_logFC | pct.1 | pct.2 | p_val_adj), block-start cols
# 2/7/12/17/22/27, with a leading title column. Read with col_names = FALSE;
# read-row 1 = title, row 2 = cluster labels, row 3 = sub-headers, row 4+ data.
# These are one-vs-rest Seurat FindAllMarkers tables for the integrated-atlas
# clusters -> positive avg_logFC defines each cell-state signature. Filter
# p_val_adj < fdr AND avg_logFC > 0, rank by avg_logFC; no UP/DN split. Sizes
# (212-306 pre-filter) already sit inside fgsea's 15-500 window, so default
# truncate_n = Inf (keep all that pass); param left tunable. Saeki's own short
# labels are kept verbatim as state tokens (cf. Gray AP/HS/BA); the full label
# goes in category / description. Collection: "Saeki-et-al 2021 integrated
# cluster markers".
read_saeki_suppl4 <- function(path, truncate_n = Inf, fdr = 0.05,
                              stage = "integrated") {
  blocks <- tibble::tribble(
    ~cid, ~start, ~token,     ~label,
    "C1",  2L, "BASALPRO", "MaSC/basal progenitor",
    "C2",  7L, "BASAL", "Basal",
    "C3", 12L, "LAPRO", "Luminal alveolar progenitor",
    "C4", 17L, "LALV",  "Luminal alveolar (mature)",
    "C5", 22L, "LHPRO", "Luminal hormone-sensing progenitor",
    "C6", 27L, "LHOR",  "Luminal hormone-sensing (mature)"
  )
  d <- suppressMessages(readxl::read_excel(
    path, col_names = FALSE, na = c("", "NA", "N/A")
  ))
  body <- d[-(1:3), , drop = FALSE]   # drop title / label / sub-header rows
  collection <- paste0(
    "Saeki-et-al 2021 integrated cluster markers | Suppl4 | ", stage, " | both")
  purrr::pmap_dfr(blocks, function(cid, start, token, label) {
    gene <- as.character(body[[start]])
    lfc  <- suppressWarnings(as.numeric(body[[start + 1L]]))
    padj <- suppressWarnings(as.numeric(body[[start + 4L]]))
    keep <- !is.na(gene) & gene != "" & !is.na(lfc) & lfc > 0 &
            !is.na(padj) & padj < fdr
    g <- tibble::tibble(gene = gene[keep], logFC = lfc[keep], padj = padj[keep]) %>%
      dplyr::arrange(dplyr::desc(logFC)) %>%
      dplyr::slice_head(n = truncate_n)
    if (nrow(g) == 0) return(NULL)
    tibble::tibble(
      set_name    = paste0("MG_", token, "_SAEKI"),
      gene        = g$gene,
      logFC       = g$logFC,
      padj        = g$padj,
      source      = "SAEKI",
      stage       = stage,
      method      = "both",
      category    = label,
      description = collection
    )
  })
}

mammary_dev_tidy_parts[["saeki_suppl4"]] <-
  read_saeki_suppl4(file.path(atlas_dir, "Saeki-et-al_2021_Suppl4.xlsx"))

# --- File 8: Saeki-et-al_2021_Suppl6.xlsx -----------------------------------
# Single sheet "Supplementary Data 6": a wide matrix (12320 genes x 38 cols).
# col 1 = title (NA in body), col 2 = gene, then four state blocks (Stem,
# Basal, Alv, Hor), each = 5 source correlation cols (_cor_Giraddi/Bach/Pal/
# This study/TM) + _mean + _rank + _mean.inv + _rank.inv. Read with
# col_names = FALSE; read-row 1 = title, row 2 = headers, row 3+ = data.
# The published scGSVA signatures are the top-N genes by <State>_rank (rank 1
# = best correlated): Stem 160, Basal 240, Alv 500, Hor 200 (paper's choices,
# tied to S5/S4/S2/S1 pseudotime). The .inv (anti-correlated) columns are
# ignored. These score whole sets per sample -> method gsva (size-exempt; Alv
# = 500 is by design). _GSVA subtoken (Decision 6) so MG_<STATE>_SAEKI_GSVA
# coexists with the Suppl4 fgsea MG_<STATE>_SAEKI sets. logFC/padj NA (rank is
# neither). Collection: "Saeki-et-al 2021 scGSVA differentiation-status
# signatures".
read_saeki_suppl6 <- function(path, stage = "integrated",
                              n_map = c(Stem = 160L, Basal = 240L,
                                        Alv = 500L, Hor = 200L)) {
  blocks <- tibble::tribble(
    ~state,  ~rank_col, ~token,  ~label,
    "Stem",   9L, "STEM",  "Stem (S5 pseudotime)",
    "Basal", 18L, "BASAL", "Basal (S4 pseudotime)",
    "Alv",   27L, "ALV",   "Luminal alveolar (S2 pseudotime)",
    "Hor",   36L, "HOR",   "Luminal hormone-sensing (S1 pseudotime)"
  )
  d <- suppressMessages(readxl::read_excel(
    path, col_names = FALSE, na = c("", "NA", "N/A")
  ))
  body     <- d[-(1:2), , drop = FALSE]    # drop title / header rows
  gene_all <- as.character(body[[2]])
  collection <- paste0(
    "Saeki-et-al 2021 scGSVA differentiation-status signatures | Suppl6 | ",
    stage, " | gsva")
  purrr::pmap_dfr(blocks, function(state, rank_col, token, label) {
    n_top <- n_map[[state]]
    rnk   <- suppressWarnings(as.numeric(body[[rank_col]]))
    keep  <- !is.na(gene_all) & gene_all != "" & !is.na(rnk) & rnk <= n_top
    g     <- gene_all[keep][order(rnk[keep])]
    if (length(g) == 0) return(NULL)
    tibble::tibble(
      set_name    = paste0("MG_", token, "_SAEKI_GSVA"),
      gene        = g,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "SAEKI",
      stage       = stage,
      method      = "gsva",
      category    = label,
      description = collection
    )
  })
}

mammary_dev_tidy_parts[["saeki_suppl6"]] <-
  read_saeki_suppl6(file.path(atlas_dir, "Saeki-et-al_2021_Suppl6.xlsx"))

# --- File 9: Henry-et-al_2021_Suppl1.xlsx -----------------------------------
# Single sheet "Sheet1", 6 columns of up-regulated gene lists, one per
# FACS-sorted mammary epithelial population. Layout: read-row 1 = a merged
# "Genes up-regulated" banner, row 2 = the cell-state labels, row 3+ = genes
# (NA-padded, ~50-63 each). No DE stats -> logFC/padj NA, kept whole; sizes sit
# inside fgsea's 15-500 window -> method fgsea. Tokens preserve the FACS markers
# (POS/NEG for +/-), per the MG_CLUSTER_I_PAL2017 multi-part-token precedent.
# Read with col_names = FALSE and verify the label row before mapping by column
# position. Collection: "Henry-et-al 2021 consensus lineage signatures".
read_henry_suppl1 <- function(path, stage = "adult") {
  blocks <- tibble::tribble(
    ~col, ~token,             ~label,
    1L, "LUMINAL_CD61POS",  "Luminal CD61+ MECs",
    2L, "LUMINAL_CD133POS", "Luminal CD133+ MECs",
    3L, "LUMINAL_CD133NEG", "Luminal CD133- MECs",
    4L, "BASAL_CD61POS",    "Basal CD61+ MECs",
    5L, "BASAL_CD61NEG",    "Basal CD61- MECs",
    6L, "MASC_CD1DPOS",     "CD1d+ MaSCs"
  )
  d <- suppressMessages(readxl::read_excel(
    path, sheet = "Sheet1", col_names = FALSE, na = c("", "NA", "N/A")
  ))
  seen <- as.character(unlist(d[2, ]))     # cell-state label row
  if (!isTRUE(all.equal(seen[blocks$col], blocks$label))) {
    warning("Henry Suppl1 label row differs from expected: ",
            paste(seen, collapse = " | "))
  }
  body <- d[-(1:2), , drop = FALSE]        # drop banner + label rows
  collection <- paste0(
    "Henry-et-al 2021 consensus lineage signatures | Suppl1 | ", stage, " | both")
  purrr::pmap_dfr(blocks, function(col, token, label) {
    genes <- as.character(body[[col]])
    genes <- genes[!is.na(genes) & genes != ""]
    if (length(genes) == 0) return(NULL)
    tibble::tibble(
      set_name    = paste0("MG_", token, "_HENRY"),
      gene        = genes,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "HENRY",
      stage       = stage,
      method      = "both",
      category    = label,
      description = collection
    )
  })
}

mammary_dev_tidy_parts[["henry_suppl1"]] <-
  read_henry_suppl1(file.path(atlas_dir, "Henry-et-al_2021_Suppl1.xlsx"))

# =============================================================================
# Consensus voter table (cross-source cell-state vocabulary)
# =============================================================================
# Defines which individual source sets VOTE for each mature cell state in the
# MG_<STATE>_CONSENSUS sets (built after all readers). User decisions
# (docs/mammary_dev_sets_catalog_w_decisions_on_consensus_and_method.md):
#   - Build EXACTLY 3 consensus sets, MATURE states only: BASAL, HR, ALV.
#     No LP / MASC / BASAL_PROG / progenitor / ATAC consensus.
#   - Combination rule: MAJORITY VOTE - keep a gene if it appears in
#     >= ceiling(n_sources/2) voting sources (union within a source first).
#   - Progenitor-specific sets EXCLUDED from voting (Saeki *PRO; Garcia-Sola
#     HORMSENSPROG / ALVPROG; Henry CD61+ basal/luminal; Garcia-Sola
#     Luminal_Progenitor): they remain individual sets but do not vote.
#   - Saeki contributes its marker sets (not the parallel pseudotime _GSVA sets).
#   - Gray AP votes for ALV (alveolar/secretory lineage type; consistent with the
#     LASP "secretory precursor" concept).
# Consensus set NAMES use the Gray-2025 vocabulary (doi:10.1016/j.devcel.2025.06.032);
# individual set names are unchanged:
#   BASAL -> BMYO (basal-myoepithelial); HR -> LHS (luminal hormone-sensing);
#   ALV -> LASP (luminal adaptive secretory precursor).
consensus_state_map <- tibble::tribble(
  ~set_name,                              ~source,      ~consensus_state,
  # BASAL (6 sources)
  "MG_BASAL_GRAY",                        "GRAY",       "BASAL",
  "MG_BASAL_PAL2017",                     "PAL2017",    "BASAL",
  "MG_BASAL_SAEKI",                       "SAEKI",      "BASAL",
  "MG_BASAL_BASAL_GARCIASOLA",            "GARCIASOLA", "BASAL",
  "MG_BASAL_MYOEPITHELIAL_GARCIASOLA",    "GARCIASOLA", "BASAL",
  "MG_BASAL_CD61NEG_HENRY",               "HENRY",      "BASAL",
  "MG_MEC_C1_HENRY",                      "HENRY",      "BASAL",
  "MG_MEC_C8_HENRY",                      "HENRY",      "BASAL",
  "MG_BASAL_GIRADDI",                     "GIRADDI",    "BASAL",
  # HR (4 sources); HORMSENSPROG excluded (progenitor)
  "MG_HS_GRAY",                           "GRAY",       "HR",
  "MG_LHOR_SAEKI",                        "SAEKI",      "HR",
  "MG_LUMINAL_HORMSENSINT_GARCIASOLA",    "GARCIASOLA", "HR",
  "MG_LUMINAL_HORMSENSDIF_GARCIASOLA",    "GARCIASOLA", "HR",
  "MG_LUMINAL_CD133POS_HENRY",            "HENRY",      "HR",
  "MG_MEC_C3_HENRY",                      "HENRY",      "HR",
  "MG_MEC_C6_HENRY",                      "HENRY",      "HR",
  "MG_MEC_C7_HENRY",                      "HENRY",      "HR",
  "MG_MEC_C9_HENRY",                      "HENRY",      "HR",
  # ALV (4 sources); ALVPROG excluded (progenitor); Gray AP included
  "MG_LALV_SAEKI",                        "SAEKI",      "ALV",
  "MG_LUMINAL_ALVSEC_GARCIASOLA",         "GARCIASOLA", "ALV",
  "MG_LUMINAL_CD133NEG_HENRY",            "HENRY",      "ALV",
  "MG_MEC_C2_HENRY",                      "HENRY",      "ALV",
  "MG_MEC_C4_HENRY",                      "HENRY",      "ALV",
  "MG_MEC_C5_HENRY",                      "HENRY",      "ALV",
  "MG_MEC_C10_HENRY",                     "HENRY",      "ALV",
  "MG_AP_GRAY",                           "GRAY",       "ALV"
)

# Canonical mature state -> consensus set token (Gray-2025 vocabulary).
consensus_state_token <- c(BASAL = "BMYO", HR = "LHS", ALV = "LASP")

# Per-state genes force-included in the consensus regardless of the majority vote.
# Esr1 is THE defining hormone-sensing marker but is a notorious scRNA-seq dropout
# (detected in only 1 of 4 HR voting sources, GRAY), so the >=2-source rule drops
# it; force it back in (user decision 2026-06-17).
consensus_force_include <- list(HR = "Esr1")

# --- Henry numbered-cluster marker supplements (Files 10 and 11) ------------
# Suppl2 (mEC, epithelial) and Suppl5 (mNEC, non-epithelial) share an identical
# layout: a single sheet of long-format Seurat FindAllMarkers output (5337 rows)
# over 15 numbered clusters. Columns: <rowname> | p_val | avg_logFC | pct.1 |
# pct.2 | p_val_adj | cluster | gene.
#
# GENE SOURCE: neither column alone is clean. The `rowname` (col 1) carries
# no-dot dedup suffixes for genes that mark >1 cluster (Igfbp4 -> "Igfbp41",
# Lef1 -> "Lef11", plus an Excel date artifact "44348" -> Jun); the explicit
# `gene` column holds the clean symbol but is NA on first occurrences (and
# mostly NA in Suppl2). dplyr::coalesce(gene, rowname) is clean in all cases:
# gene where present, else the (clean) first-occurrence rowname.
#
# All avg_logFC > 0 (one-vs-rest positive markers). Filter p_val_adj < fdr,
# rank by avg_logFC, cap at truncate_n (default 200) so large clusters stay in
# fgsea's 15-500 window. Numbered clusters -> MG_<PREFIX>_C<n>_HENRY (MEC vs
# MNEC). A state_map (cluster -> parent cell type, from the UMAP) enriches the
# category and, for mEC, drives consensus voting (see consensus_state_map);
# mNEC stay descriptive (non-epithelial / contamination markers).
.read_henry_cluster_markers <- function(path, sheet, prefix, cluster_label,
                                         suppl, truncate_n = 200, fdr = 0.05,
                                         stage = "adult",
                                         state_map = character(0)) {
  d <- suppressMessages(readxl::read_excel(
    path, sheet = sheet, na = c("", "NA", "N/A")
  ))
  names(d)[1] <- "rowname"
  d <- d %>%
    dplyr::transmute(
      gene    = dplyr::coalesce(as.character(gene), as.character(rowname)),
      logFC   = as.numeric(avg_logFC),
      padj    = as.numeric(p_val_adj),
      cluster = as.integer(cluster)
    ) %>%
    dplyr::filter(!is.na(gene), gene != "", !is.na(logFC), logFC > 0,
                  !is.na(padj), padj < fdr)
  collection <- paste0(
    "Henry-et-al 2021 ", cluster_label, " cluster markers | ", suppl, " | ",
    stage, " | both")
  purrr::map_dfr(sort(unique(d$cluster)), function(cl) {
    dd <- d %>%
      dplyr::filter(cluster == cl) %>%
      dplyr::arrange(dplyr::desc(logFC)) %>%
      dplyr::slice_head(n = truncate_n)
    if (nrow(dd) == 0) return(NULL)
    ann <- unname(state_map[as.character(cl)])  # parent cell type (UMAP)
    cat_txt <- if (length(ann) == 0 || is.na(ann))
                 paste0(cluster_label, " cluster ", cl)
               else paste0(cluster_label, " cluster ", cl, " (", ann, ")")
    tibble::tibble(
      set_name    = paste0("MG_", prefix, "_C", cl, "_HENRY"),
      gene        = dd$gene,
      logFC       = dd$logFC,
      padj        = dd$padj,
      source      = "HENRY",
      stage       = stage,
      method      = "both",
      category    = cat_txt,
      description = collection
    )
  })
}

# File 10: Suppl2 - mEC (epithelial) clusters. C1-C10 annotated to cell states
# (per user's UMAP), C11-C15 descriptive. The annotated states also feed the
# consensus_state_map above.
read_henry_suppl2 <- function(path, truncate_n = 200, fdr = 0.05,
                              stage = "adult") {
  .read_henry_cluster_markers(
    path, sheet = "combined_sobj2_Epith_Clutsers_m",
    prefix = "MEC", cluster_label = "mEC", suppl = "Suppl2",
    truncate_n = truncate_n, fdr = fdr, stage = stage,
    state_map = c(
      "1"  = "basal",                   "8"  = "basal",
      "2"  = "luminal alveolar",        "4"  = "luminal alveolar",
      "5"  = "luminal alveolar",        "10" = "luminal alveolar",
      "3"  = "luminal hormone-sensing", "6"  = "luminal hormone-sensing",
      "7"  = "luminal hormone-sensing", "9"  = "luminal hormone-sensing"))
}

# File 11: Suppl5 - mNEC (non-epithelial) clusters. Kept for contamination
# checks; no cell-state annotation, no consensus voting.
read_henry_suppl5 <- function(path, truncate_n = 200, fdr = 0.05,
                              stage = "adult") {
  .read_henry_cluster_markers(
    path, sheet = "combined_sobj2_NonEpith_Clutser",
    prefix = "MNEC", cluster_label = "mNEC", suppl = "Suppl5",
    truncate_n = truncate_n, fdr = fdr, stage = stage,
    state_map = character(0))
}

mammary_dev_tidy_parts[["henry_suppl2"]] <-
  read_henry_suppl2(file.path(atlas_dir, "Henry-et-al_2021_Suppl2.xlsx"))

mammary_dev_tidy_parts[["henry_suppl5"]] <-
  read_henry_suppl5(file.path(atlas_dir, "Henry-et-al_2021_Suppl5.xlsx"))

# --- File 12: Giraddi-et-al_2018_Suppl3.xlsx --------------------------------
# Multi-sheet NMF-signature workbook. We extract 12 curated gene lists (the
# ClusterDesignations and "fMaSC Cell Surface" sheets are ignored). Three
# column shapes, all driven by giraddi_cfg below:
#   (1) "Sig" intersection columns - the LAST column of the fMaSC / MMPr /
#       Matrix / Immune / Basal / Luminal sheets (intersection of the per-
#       comparison pairwise-RP lists). Row 1 of that column is a secondary
#       label ("fMaSC Signature", "MMPr-Sig", ...) -> drop_label = TRUE.
#   (2) Balancer signatures sheet - "Basal Balancer Sig" / "Luminal Balancer
#       Sig" columns; the header IS the label, genes from row 1.
#   (3) subcluster gene columns - "5a genes"/"5bgenes" (fMaSC subclusters,
#       Group 5a/5b) and "Group 6a"/"Group 6b" (MMPr subclusters). The trailing
#       GO-enrichment columns on those sheets are ignored.
# These are whole NMF signatures -> method gsva (size-exempt). No DE stats ->
# logFC/padj NA. Consensus mapping is intentionally omitted (left descriptive).
# Collection: "Giraddi-et-al 2018 NMF signature".
giraddi_cfg <- tibble::tribble(
  ~sheet,                ~col_ref,               ~drop_label, ~token,            ~label,                           ~stage,
  "fMaSC",               "LAST",                 TRUE,  "FMASC",            "fMaSC NMF signature",            "embryonic",
  "MMPr",                "LAST",                 TRUE,  "MMPR",             "MMPr NMF signature",             "postnatal",
  "Matrix",              "LAST",                 TRUE,  "MATRIX",           "Matrix (stromal) NMF signature", "developmental",
  "Immune",              "LAST",                 TRUE,  "IMMUNE",           "Immune NMF signature",           "developmental",
  "Basal",               "LAST",                 TRUE,  "BASAL",            "Adult basal NMF signature",      "adult",
  "Luminal",             "LAST",                 TRUE,  "LUMINAL",          "Adult luminal NMF signature",    "adult",
  "Balancer signatures", "Basal Balancer Sig",   FALSE, "BASAL_BALANCER",   "Basal balancer signature",       "adult",
  "Balancer signatures", "Luminal Balancer Sig", FALSE, "LUMINAL_BALANCER", "Luminal balancer signature",     "adult",
  "fMaSCsubclusters",    "5a genes",             FALSE, "FMASC_5A",         "fMaSC subcluster 5a (Group 5a)", "embryonic",
  "fMaSCsubclusters",    "5bgenes",              FALSE, "FMASC_5B",         "fMaSC subcluster 5b (Group 5b)", "embryonic",
  "MMPrsubclusters",     "Group 6a",             FALSE, "MMPR_6A",          "MMPr subcluster 6a (Group 6a)",  "postnatal",
  "MMPrsubclusters",     "Group 6b",             FALSE, "MMPR_6B",          "MMPr subcluster 6b (Group 6b)",  "postnatal"
)

read_giraddi_suppl3 <- function(path, cfg = giraddi_cfg) {
  purrr::pmap_dfr(cfg, function(sheet, col_ref, drop_label, token, label, stage) {
    d <- suppressMessages(readxl::read_excel(
      path, sheet = sheet, na = c("", "NA", "N/A")
    ))
    col <- if (identical(col_ref, "LAST")) d[[ncol(d)]] else d[[col_ref]]
    col <- as.character(col)
    if (isTRUE(drop_label)) col <- col[-1]   # drop the secondary "*-Sig" label
    genes <- col[!is.na(col) & col != ""]
    genes <- unique(genes)
    if (length(genes) == 0) return(NULL)
    tibble::tibble(
      set_name    = paste0("MG_", token, "_GIRADDI"),
      gene        = genes,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "GIRADDI",
      stage       = stage,
      method      = "gsva",
      category    = label,
      description = paste0(
        "Giraddi-et-al 2018 NMF signature | Suppl3 | ", stage, " | gsva")
    )
  })
}

mammary_dev_tidy_parts[["giraddi_suppl3"]] <-
  read_giraddi_suppl3(file.path(atlas_dir, "Giraddi-et-al_2018_Suppl3.xlsx"))

# --- File 13: Scheele-et-al_2017_Suppl1.xlsx --------------------------------
# Nine sheets "Cluster 1".."Cluster 9", each a one-vs-rest StemID DE table:
# GENEID | Mean non-cluster | Mean cluster | Fold Change | P-value. Two source
# quirks: (1) "Fold Change" is a RATIO (mean cluster / mean non-cluster), not a
# log - FC > 1 = up in cluster, FC < 1 = a marker of OTHER clusters; we keep the
# up-in-cluster signature (FC > 1) and store logFC = log2(FC). (2) "P-value" is
# RAW (the source ships no adjusted p); it is carried in the padj column as a
# pragmatic stand-in (these tables are already significance-filtered marker
# lists - the p < fdr guard is a near no-op). Post-filter sizes are 26-182, all
# inside fgsea's 15-500 window -> method fgsea, kept whole (no truncation).
# Numbered clusters -> MG_CLUSTER_<n>_SCHEELE (cf. Pal MG_CLUSTER_<roman>).
# state_map carries the likely cell identity (from top up-markers) into the
# category for readability ONLY - these are deliberately NOT added to
# consensus_state_map: Scheele is a TEB/puberty-specific context and must not
# vote against the adult/integrated consensus states. Stage pubertal.
# Collection: "Scheele-et-al 2017 StemID pubertal cluster markers".
read_scheele_suppl1 <- function(path, fdr = 0.05, truncate_n = Inf,
                                stage = "pubertal",
                                state_map = c(
                                  "1" = "hormone-sensing",
                                  "2" = "alveolar",
                                  "3" = "alveolar",
                                  "4" = "stromal",
                                  "5" = "luminal",
                                  "6" = "basal",
                                  "7" = "proliferating",
                                  "8" = "mixed/secretory",
                                  "9" = "basal")) {
  sheets <- readxl::excel_sheets(path)        # "Cluster 1" .. "Cluster 9"
  collection <- paste0(
    "Scheele-et-al 2017 StemID pubertal cluster markers | Suppl1 | ",
    stage, " | gsva")
  purrr::map_dfr(sheets, function(sh) {
    n <- as.integer(stringr::str_extract(sh, "[0-9]+"))
    d <- suppressMessages(readxl::read_excel(
      path, sheet = sh, na = c("", "NA", "N/A")
    ))
    names(d) <- c("gene", "mean_non", "mean_clu", "FC", "pval")
    dd <- d %>%
      dplyr::transmute(
        gene  = as.character(gene),
        FC    = as.numeric(FC),
        logFC = log2(as.numeric(FC)),
        padj  = as.numeric(pval)              # raw p-value (no adjusted p shipped)
      ) %>%
      dplyr::filter(!is.na(gene), gene != "", !is.na(FC), FC > 1,
                    !is.na(padj), padj < fdr) %>%
      dplyr::arrange(dplyr::desc(FC)) %>%
      dplyr::slice_head(n = truncate_n)
    if (nrow(dd) == 0) return(NULL)
    ann <- unname(state_map[as.character(n)])       # likely identity (markers)
    cat_txt <- if (length(ann) == 0 || is.na(ann))
                 paste0("StemID cluster ", n)
               else paste0("StemID cluster ", n, " (", ann, ")")
    tibble::tibble(
      set_name    = paste0("MG_CLUSTER_", n, "_SCHEELE"),
      gene        = dd$gene,
      logFC       = dd$logFC,
      padj        = dd$padj,
      source      = "SCHEELE",
      stage       = stage,
      method      = "gsva",
      category    = cat_txt,
      description = collection
    )
  })
}

mammary_dev_tidy_parts[["scheele_suppl1"]] <-
  read_scheele_suppl1(file.path(atlas_dir, "Scheele-et-al_2017_Suppl1.xlsx"))

# --- Garcia-Sola named-cluster marker supplements (File 14; 15 confirmed same)-
# Suppl1 is a single sheet of long-format Seurat FindAllMarkers output with a
# NAMED `cluster` column (cell types, e.g. Luminal_Progenitor) - no leading
# rowname column, gene column fully populated, all avg_logFC > 0 (one-vs-rest
# positive markers). Filter p_val_adj < fdr, rank by avg_logFC, cap at
# truncate_n (default 200) so large clusters (Inmuno 606, Myoepithelial 537,
# HormSensDif 517) stay inside fgsea's 15-500 window. The cluster name is
# slugified into the token (MG_<SLUG>_GARCIASOLA, faithful to the source's own
# nomenclature) and kept verbatim in category. Consensus mapping is decided at
# the review stop (proposed there), not auto-committed. Stage fuzzy for this
# global atlas -> stage "integrated" (feeds from many studies; user 2026-06-16).
# Shared core anticipates the Suppl2/Suppl3 trajectory files having same layout.
.read_garciasola_markers <- function(path, sheet, suppl, stage = "integrated",
                                     truncate_n = 200, fdr = 0.05,
                                     token_prefix = "",
                                     collection_label = "cell-type cluster markers") {
  d <- suppressMessages(readxl::read_excel(
    path, sheet = sheet, na = c("", "NA", "N/A")
  ))
  d <- d %>%
    dplyr::transmute(
      gene    = as.character(gene),
      logFC   = as.numeric(avg_logFC),
      padj    = as.numeric(p_val_adj),
      cluster = as.character(cluster)
    ) %>%
    dplyr::filter(!is.na(gene), gene != "", !is.na(cluster),
                  !is.na(logFC), logFC > 0, !is.na(padj), padj < fdr)
  collection <- paste0(
    "Garcia-Sola-et-al 2021 ", collection_label, " | ", suppl, " | ",
    stage, " | both")
  slug <- function(x) toupper(gsub("[^A-Za-z0-9]+", "_", x))
  purrr::map_dfr(sort(unique(d$cluster)), function(cl) {
    dd <- d %>%
      dplyr::filter(cluster == cl) %>%
      dplyr::arrange(dplyr::desc(logFC)) %>%
      dplyr::slice_head(n = truncate_n)
    if (nrow(dd) == 0) return(NULL)
    tibble::tibble(
      set_name    = paste0("MG_", token_prefix, slug(cl), "_GARCIASOLA"),
      gene        = dd$gene,
      logFC       = dd$logFC,
      padj        = dd$padj,
      source      = "GARCIASOLA",
      stage       = stage,
      method      = "both",
      category    = cl,
      description = collection
    )
  })
}

read_garciasola_suppl1 <- function(path, truncate_n = 200, fdr = 0.05,
                                   stage = "integrated") {
  .read_garciasola_markers(
    path, sheet = "CellType_Markers", suppl = "Suppl1",
    stage = stage, truncate_n = truncate_n, fdr = fdr,
    collection_label = "cell-type cluster markers")
}

mammary_dev_tidy_parts[["garciasola_suppl1"]] <-
  read_garciasola_suppl1(file.path(atlas_dir, "Garcia-Sola-et-al_2021_Suppl1.xlsx"))

# Suppl2 (File 15) is the SAME long-Seurat layout (single sheet HS_Markers; cols
# p_val/avg_logFC/pct.1/pct.2/p_val_adj/cluster/gene; all avg_logFC > 0) but the
# `cluster` column is NUMERIC 0-9 - the hormone-sensing (HS) pseudotime trajectory
# subclusters. A bare slug would give meaningless MG_0_GARCIASOLA, so token_prefix
# "HS_C" yields MG_HS_C0_GARCIASOLA ... MG_HS_C9_GARCIASOLA. Descriptive only - NOT
# in the consensus map: these dissect the SAME hormone-sensing lineage already
# represented by Suppl1's HormSens sets (committed to HR), so voting them in would
# double-count Garcia-Sola into HR.
read_garciasola_suppl2 <- function(path, truncate_n = 200, fdr = 0.05,
                                   stage = "integrated") {
  .read_garciasola_markers(
    path, sheet = "HS_Markers", suppl = "Suppl2",
    stage = stage, truncate_n = truncate_n, fdr = fdr,
    token_prefix = "HS_C",
    collection_label = "HS-trajectory cluster markers")
}

mammary_dev_tidy_parts[["garciasola_suppl2"]] <-
  read_garciasola_suppl2(file.path(atlas_dir, "Garcia-Sola-et-al_2021_Suppl2.xlsx"))

# Suppl3 (File 16) is the alveolar (Alv) pseudotime trajectory - same long-Seurat
# layout (single sheet Alveolar_Markers; NUMERIC cluster 0-10; all avg_logFC > 0).
# token_prefix "ALV_C" -> MG_ALV_C0_GARCIASOLA ... MG_ALV_C10_GARCIASOLA.
# Descriptive only - NOT in the consensus map: dissects the SAME alveolar lineage
# already represented by Suppl1's AlvProg/AlvSec sets (committed to ALV).
read_garciasola_suppl3 <- function(path, truncate_n = 200, fdr = 0.05,
                                   stage = "integrated") {
  .read_garciasola_markers(
    path, sheet = "Alveolar_Markers", suppl = "Suppl3",
    stage = stage, truncate_n = truncate_n, fdr = fdr,
    token_prefix = "ALV_C",
    collection_label = "Alv-trajectory cluster markers")
}

mammary_dev_tidy_parts[["garciasola_suppl3"]] <-
  read_garciasola_suppl3(file.path(atlas_dir, "Garcia-Sola-et-al_2021_Suppl3.xlsx"))


# --- Chung-et-al 2019 ATAC-seq cluster signatures (File 17) ------------------
# Suppl3 = a SINGLE sheet "Cluster-specific signatures" with a wide-block layout:
# row 1 is a table title, row 2 holds the column labels, genes run from row 3
# down. 12 columns, one set per column (col 10 is empty -> skipped). Labels are
# Fetal/Basal/LP/ML/Cluster6/fetal_Ba-like/fetal_LP-like crossed with _open or
# _closed (chromatin accessibility, NOT expression markers). The table carries no
# per-gene DE statistics, so these are membership lists kept WHOLE -> method
# "gsva"; logFC/padj NA. The `_ATAC` subtoken (Decision 6) marks the assay; the
# open/closed direction stays in the label slug
# (MG_FETAL_OPEN_CHUNG_ATAC, MG_BASAL_CLOSED_CHUNG_ATAC, ...). Sizes 19-300.
# DESCRIPTIVE only - NOT in the consensus map: chromatin-accessible/closed genes
# are a different modality from the scRNA expression markers the consensus
# intersects, so they would dilute rather than reinforce the cell-state signal.
# Stage "developmental": the atlas spans fetal MaSC + adult Basal/LP/ML lineages.
read_chung_suppl3 <- function(path, sheet = "Cluster-specific signatures",
                              stage = "developmental") {
  d <- suppressMessages(readxl::read_excel(
    path, sheet = sheet, col_names = FALSE, na = c("", "NA", "N/A")
  ))
  labels <- as.character(unlist(d[2, ], use.names = FALSE))
  body   <- d[-(1:2), , drop = FALSE]
  collection <- paste0(
    "Chung-et-al 2019 ATAC-seq cluster-specific open/closed genes | Suppl3 | ",
    stage, " | gsva")
  slug <- function(x) toupper(gsub("[^A-Za-z0-9]+", "_", x))
  keep <- which(!is.na(labels) & labels != "")
  purrr::map_dfr(keep, function(j) {
    genes <- as.character(body[[j]])
    genes <- genes[!is.na(genes) & genes != ""]
    genes <- unique(genes)
    if (length(genes) == 0) return(NULL)
    tibble::tibble(
      set_name    = paste0("MG_", slug(labels[j]), "_CHUNG_ATAC"),
      gene        = genes,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "CHUNG",
      stage       = stage,
      method      = "gsva",
      category    = labels[j],
      description = collection
    )
  })
}

mammary_dev_tidy_parts[["chung_suppl3"]] <-
  read_chung_suppl3(file.path(atlas_dir, "Chung-et-al_2019_Suppl3.xlsx"))

# --- Chung-et-al 2019 Suppl2 (File 18) -- DEFERRED to script 07, no reader ----
# Suppl2 ("chromVar_TF_clusters") is 148 transcription-factor IDENTITIES, not
# target-gene sets: each TF has a chromVAR consensus cluster (1-8) annotated to a
# mammary state (1 Basal/fetal1 n=23, 2 Repressive 12, 3 ML1 15, 4 ML2 59,
# 5 Basal/fetal2 16, 6 LP1 8, 7 LP2 10, 8 Others 5). User decision 2026-06-16:
# do NOT emit MG_* sets here; this is a candidate-regulator reference that feeds
# the script-07 TF_targets panel (alongside NRF1/GABPA/ESRRA/PPARGC1A/MYC).
# 07 reads it directly from the staged xlsx; nothing is accumulated in 06.


# =============================================================================
# Consensus sets (cross-source majority vote; mature states only)
# =============================================================================
# For each mature state (BASAL/HR/ALV), union the voting sets WITHIN each source,
# then keep genes present in >= ceiling(n_sources/2) sources. Emit as
# MG_<BMYO|LHS|LASP>_CONSENSUS (Gray-2025 vocabulary). See consensus_state_map.
.build_consensus_sets <- function(tidy_parts, voter_map, token_map,
                                  force_map = list()) {
  sl_all <- tidy_to_setlist(dplyr::bind_rows(tidy_parts))
  purrr::map_dfr(names(token_map), function(st) {
    rows  <- dplyr::filter(voter_map, consensus_state == st)
    srcs  <- sort(unique(rows$source))
    n_src <- length(srcs)
    need  <- ceiling(n_src / 2)
    # union of member genes within each voting source
    per_src <- lapply(srcs, function(s) {
      sets <- rows$set_name[rows$source == s]
      sort(unique(unlist(sl_all[sets], use.names = FALSE)))
    })
    tab <- table(unlist(per_src, use.names = FALSE))
    maj <- sort(names(tab)[tab >= need])
    # force-include defining markers that the majority rule would otherwise drop
    forced <- setdiff(force_map[[st]], maj)
    maj    <- sort(unique(c(maj, force_map[[st]])))
    if (length(maj) == 0) return(NULL)
    force_note <- if (length(forced) > 0)
      paste0(" | force-included: ", paste(forced, collapse = ", ")) else ""
    tibble::tibble(
      set_name    = paste0("MG_", token_map[[st]], "_CONSENSUS"),
      gene        = maj,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "CONSENSUS",
      stage       = "integrated",
      method      = "both",
      category    = paste0(st, " consensus (", token_map[[st]], ")"),
      description = paste0(
        "Cross-source majority-vote consensus (>= ", need, "/", n_src,
        " sources) | mature ", st, " state -> ", token_map[[st]],
        " (Gray-2025 vocabulary, doi:10.1016/j.devcel.2025.06.032) | sources: ",
        paste(srcs, collapse = ", "), force_note, " | both")
    )
  })
}

mammary_dev_tidy_parts[["consensus"]] <-
  .build_consensus_sets(mammary_dev_tidy_parts, consensus_state_map,
                        consensus_state_token, consensus_force_include)


# =============================================================================
# Mammary signalling-pathway sets (curated MSigDB subset)
# =============================================================================
# Curated canonical signalling pathways for the developmental signalling axes
# documented in docs/mammary_dev_signalling.md (Wnt, Notch, FGF, Hedgehog,
# EGF/ERBB, IGF/GH, Estrogen/ER, Progesterone/RANKL, JAK-STAT5/Prolactin,
# TGF-beta/STAT3). PTHrP is dropped: MSigDB ships no usable canonical PTHrP set.
#
# These are MSigDB-verbatim membership lists already pulled by 01_pull_msigdb.R
# (the whole C2:CP collection + Hallmark), so 06 only SUBSETS and RETAGS them as
# Mammary_development - it does NOT re-pull. msigdb symbols are already mouse, so
# no human_to_mouse(). Sets are tagged method "both": fgsea-usable (sizes mostly
# 15-500) and gsva-usable (size-exempt). MG_SIG_RANKL_BIOCARTA (12) and
# MG_SIG_PRL_PID (14) sit just below the fgsea 15-gene floor - kept as valid gsva
# membership lists; fgsea simply has low power on them.
# Names are re-prefixed MG_SIG_<AXIS>_<SRC>; the verbatim gs_name is kept in the
# description for provenance. source token "MSIGDB" distinguishes them from the
# atlas/CONSENSUS sources.
.msigdb_path <- here::here("results", "msigdb_sets.rds")
if (!file.exists(.msigdb_path)) {
  stop(".msigdb_path not found: ", .msigdb_path,
       " - run R/01_pull_msigdb.R first")
}
.msigdb <- readRDS(.msigdb_path)

signalling_map <- tibble::tribble(
  ~set_name,                  ~gs_name,                                                                  ~axis,                     ~stage,
  "MG_SIG_WNT_HALLMARK",      "HALLMARK_WNT_BETA_CATENIN_SIGNALING",                                     "Wnt/beta-catenin",        "embryonic/pubertal",
  "MG_SIG_WNT_REACTOME",      "REACTOME_SIGNALING_BY_WNT",                                               "Wnt/beta-catenin",        "embryonic/pubertal",
  "MG_SIG_WNT_KEGG",          "KEGG_WNT_SIGNALING_PATHWAY",                                              "Wnt/beta-catenin",        "embryonic/pubertal",
  "MG_SIG_NOTCH_HALLMARK",    "HALLMARK_NOTCH_SIGNALING",                                                "Notch",                   "postnatal",
  "MG_SIG_NOTCH_REACTOME",    "REACTOME_SIGNALING_BY_NOTCH",                                             "Notch",                   "postnatal",
  "MG_SIG_NOTCH_KEGG",        "KEGG_NOTCH_SIGNALING_PATHWAY",                                            "Notch",                   "postnatal",
  "MG_SIG_NOTCH_HESHEY_PID",  "PID_HES_HEY_PATHWAY",                                                     "Notch",                   "postnatal",
  "MG_SIG_FGF_REACTOME",      "REACTOME_SIGNALING_BY_FGFR",                                              "FGF",                     "embryonic/pubertal",
  "MG_SIG_FGFR2_REACTOME",    "REACTOME_SIGNALING_BY_FGFR2",                                             "FGF",                     "embryonic/pubertal",
  "MG_SIG_FGF_PID",           "PID_FGF_PATHWAY",                                                         "FGF",                     "embryonic/pubertal",
  "MG_SIG_HH_HALLMARK",       "HALLMARK_HEDGEHOG_SIGNALING",                                             "Hedgehog",                "embryonic",
  "MG_SIG_HH_REACTOME",       "REACTOME_SIGNALING_BY_HEDGEHOG",                                          "Hedgehog",                "embryonic",
  "MG_SIG_HH_KEGG",           "KEGG_HEDGEHOG_SIGNALING_PATHWAY",                                         "Hedgehog",                "embryonic",
  "MG_SIG_HH_GLI_PID",        "PID_HEDGEHOG_GLI_PATHWAY",                                                "Hedgehog",                "embryonic",
  "MG_SIG_ERBB_KEGG",         "KEGG_ERBB_SIGNALING_PATHWAY",                                             "EGF/ERBB",                "pubertal",
  "MG_SIG_EGFR_REACTOME",     "REACTOME_SIGNALING_BY_EGFR",                                              "EGF/ERBB",                "pubertal",
  "MG_SIG_EGF_WP",            "WP_EGFEGFR_SIGNALING",                                                    "EGF/ERBB",                "pubertal",
  "MG_SIG_ERBB1_PID",         "PID_ERBB1_DOWNSTREAM_PATHWAY",                                            "EGF/ERBB",                "pubertal",
  "MG_SIG_IGF1_REACTOME",     "REACTOME_SIGNALING_BY_TYPE_1_INSULIN_LIKE_GROWTH_FACTOR_1_RECEPTOR_IGF1R", "IGF/GH",                 "pubertal",
  "MG_SIG_IGF1_PID",          "PID_IGF1_PATHWAY",                                                        "IGF/GH",                  "pubertal",
  "MG_SIG_GH_REACTOME",       "REACTOME_GROWTH_HORMONE_RECEPTOR_SIGNALING",                              "IGF/GH",                  "pubertal",
  "MG_SIG_PI3K_AKT_HALLMARK", "HALLMARK_PI3K_AKT_MTOR_SIGNALING",                                        "IGF/GH",                  "pubertal",
  "MG_SIG_ER_HALLMARK_EARLY", "HALLMARK_ESTROGEN_RESPONSE_EARLY",                                        "Estrogen/ER",             "pubertal",
  "MG_SIG_ER_HALLMARK_LATE",  "HALLMARK_ESTROGEN_RESPONSE_LATE",                                         "Estrogen/ER",             "pubertal",
  "MG_SIG_ER_REACTOME",       "REACTOME_ESTROGEN_DEPENDENT_GENE_EXPRESSION",                             "Estrogen/ER",             "pubertal",
  "MG_SIG_ER_WP",             "WP_ESTROGEN_SIGNALING",                                                   "Estrogen/ER",             "pubertal",
  "MG_SIG_RANKL_WP",          "WP_RANKLRANK_SIGNALING",                                                  "Progesterone/RANKL",      "pregnancy",
  "MG_SIG_RANKL_BIOCARTA",    "BIOCARTA_RANKL_PATHWAY",                                                  "Progesterone/RANKL",      "pregnancy",
  "MG_SIG_STAT5_HALLMARK",    "HALLMARK_IL2_STAT5_SIGNALING",                                            "JAK2/STAT5 (Prolactin)",  "pregnancy/lactation",
  "MG_SIG_JAKSTAT_KEGG",      "KEGG_JAK_STAT_SIGNALING_PATHWAY",                                         "JAK2/STAT5 (Prolactin)",  "pregnancy/lactation",
  "MG_SIG_PRL_WP",            "WP_PROLACTIN_SIGNALING",                                                  "JAK2/STAT5 (Prolactin)",  "pregnancy/lactation",
  "MG_SIG_PRL_PID",           "PID_PRL_SIGNALING_EVENTS_PATHWAY",                                        "JAK2/STAT5 (Prolactin)",  "pregnancy/lactation",
  "MG_SIG_TGFB_HALLMARK",     "HALLMARK_TGF_BETA_SIGNALING",                                             "TGF-beta/STAT3",          "puberty/involution",
  "MG_SIG_TGFB_KEGG",         "KEGG_TGF_BETA_SIGNALING_PATHWAY",                                         "TGF-beta/STAT3",          "puberty/involution",
  "MG_SIG_TGFB_REACTOME",     "REACTOME_SIGNALING_BY_TGFB_FAMILY_MEMBERS",                               "TGF-beta/STAT3",          "puberty/involution",
  "MG_SIG_STAT3_HALLMARK",    "HALLMARK_IL6_JAK_STAT3_SIGNALING",                                        "TGF-beta/STAT3",          "puberty/involution",
  "MG_SIG_SMAD23_PID",        "PID_SMAD2_3NUCLEAR_PATHWAY",                                              "TGF-beta/STAT3",          "puberty/involution"
)

# Subset msigdb to the curated sets and emit the standard tidy schema.
read_signalling_sets <- function(msigdb, map) {
  missing <- setdiff(map$gs_name, unique(msigdb$gs_name))
  if (length(missing) > 0) {
    warning("signalling gs_name(s) absent from msigdb_sets.rds (MSigDB drift?): ",
            paste(missing, collapse = ", "))
  }
  msigdb %>%
    dplyr::filter(gs_name %in% map$gs_name) %>%
    dplyr::inner_join(map, by = "gs_name") %>%
    dplyr::transmute(
      set_name,
      gene        = mouse_symbol,
      logFC       = NA_real_,
      padj        = NA_real_,
      source      = "MSIGDB",
      stage,
      method      = "both",
      category    = paste0("signalling: ", axis),
      description = paste0(
        axis, " signalling axis | MSigDB ", gs_name,
        " (", gs_collection, " ", gs_subcollection, ") | both")
    )
}

mammary_dev_tidy_parts[["signalling"]] <-
  read_signalling_sets(.msigdb, signalling_map)


# =============================================================================
# Final assembly + save
# =============================================================================
mammary_dev_tidy            <- dplyr::bind_rows(mammary_dev_tidy_parts)
mammary_dev_sets            <- tidy_to_setlist(mammary_dev_tidy)
mammary_dev_sets_provenance <- tidy_to_provenance(mammary_dev_tidy)

.results_dir <- here::here("results")
if (!dir.exists(.results_dir)) dir.create(.results_dir, recursive = TRUE)
saveRDS(mammary_dev_tidy,
        file.path(.results_dir, "mammary_dev_tidy.rds"))
saveRDS(mammary_dev_sets,
        file.path(.results_dir, "mammary_dev_sets.rds"))
saveRDS(mammary_dev_sets_provenance,
        file.path(.results_dir, "mammary_dev_sets_provenance.rds"))


# === interactive sanity checks / inspection (not executed by source()) ======
if (FALSE) {

  # ---- File 1 inspection: Gray-et-al_2023_Suppl1.xlsx (major-type BA/HS/AP) --
  f1 <- file.path(atlas_dir, "Gray-et-al_2023_Suppl1.xlsx")
  readxl::excel_sheets(f1)

  for (sh in readxl::excel_sheets(f1)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f1, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 1 review: emitted sets + provenance -----------------------------
  g1 <- mammary_dev_tidy_parts[["gray_suppl1"]]
  dplyr::count(g1, set_name, source, method, stage) %>% print()
  g1_sets <- tidy_to_setlist(g1)
  lengths(g1_sets) %>% print()              # set sizes (gsva: large is fine)
  lapply(g1_sets, utils::head, 8) %>% print()
  tidy_to_provenance(g1) %>% print()

  # ---- File 2 inspection: Gray-et-al_2023_Suppl4.xlsx (TEB vs ductal DE) -----
  f2 <- file.path(atlas_dir, "Gray-et-al_2023_Suppl4.xlsx")
  readxl::excel_sheets(f2)

  for (sh in readxl::excel_sheets(f2)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f2, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 2 review: emitted sets + provenance -----------------------------
  g4 <- mammary_dev_tidy_parts[["gray_suppl4"]]
  dplyr::count(g4, set_name, source, method, stage) %>% print()
  g4_sets <- tidy_to_setlist(g4)
  lengths(g4_sets) %>% print()              # fgsea: expect <= truncate_n (150)
  lapply(g4_sets, utils::head, 8) %>% print()
  # sanity: PER-SET signed split + ranges (UP all log2FC>0, DN all <0).
  # Per set_name, not pooled by direction - pooling masks per-lineage detail
  # (the weakest lineage's near-cutoff genes would dominate worst_padj).
  g4 %>%
    dplyr::group_by(set_name) %>%
    dplyr::summarise(n = dplyr::n(),
                     min_lfc = min(logFC), max_lfc = max(logFC),
                     worst_padj = max(padj), .groups = "drop") %>%
    print(n = Inf)
  tidy_to_provenance(g4) %>% print()

  # ---- File 3 inspection: Gray-et-al_2023_Suppl2.xlsx (HE vs LE subtype DE) --
  f3 <- file.path(atlas_dir, "Gray-et-al_2023_Suppl2.xlsx")
  readxl::excel_sheets(f3)

  for (sh in readxl::excel_sheets(f3)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f3, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 3 review: emitted sets + provenance -----------------------------
  g2 <- mammary_dev_tidy_parts[["gray_suppl2"]]
  dplyr::count(g2, set_name, source, method, stage) %>% print()
  g2_sets <- tidy_to_setlist(g2)
  g2 %>% dplyr::group_by(set_name) %>%
    dplyr::summarise(n = dplyr::n(), min_lfc = min(logFC), max_lfc = max(logFC),
                     worst_padj = max(padj), .groups = "drop") %>%
    print(n = Inf)
  lapply(g2_sets, utils::head, 8) %>% print()
  tidy_to_provenance(g2) %>% print()

  # diagnostic: is Score signed? (read one sheet raw, score range by lfc sign)
  raw_ba <- suppressMessages(readxl::read_excel(
    file.path(atlas_dir, "Gray-et-al_2023_Suppl4.xlsx"), sheet = "BA_TEBvsDuct"
  ))
  raw_ba %>%
    dplyr::mutate(lfc_sign = ifelse(log2FC > 0, "TEB_up(+lfc)", "ductal_up(-lfc)")) %>%
    dplyr::group_by(lfc_sign) %>%
    dplyr::summarise(min_score = min(Score), max_score = max(Score),
                     n = dplyr::n(), .groups = "drop") %>% print()
  # if ductal_up rows show negative Score -> Score is signed (abs() handles it);
  # if both groups are positive -> Score is unsigned magnitude.

  # ---- File 4 inspection: Pal-et-al_2017_Suppl3.xlsx (200 basal/200 luminal) -
  f4 <- file.path(atlas_dir, "Pal-et-al_2017_Suppl3.xlsx")
  readxl::excel_sheets(f4)

  for (sh in readxl::excel_sheets(f4)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f4, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 4 review: emitted sets + provenance -----------------------------
  p3 <- mammary_dev_tidy_parts[["pal2017_suppl3"]]
  dplyr::count(p3, set_name, source, method, stage) %>% print()
  p3_sets <- tidy_to_setlist(p3)
  lengths(p3_sets) %>% print()              # expect ~200 each
  lapply(p3_sets, utils::head, 8) %>% print()
  tidy_to_provenance(p3) %>% print()

  # ---- File 5 inspection: Pal-et-al_2017_Suppl2.xlsx (timeline clusters I-VI) -
  f5 <- file.path(atlas_dir, "Pal-et-al_2017_Suppl2.xlsx")
  readxl::excel_sheets(f5)

  for (sh in readxl::excel_sheets(f5)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f5, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 5 review: emitted sets + provenance -----------------------------
  p2 <- mammary_dev_tidy_parts[["pal2017_suppl2"]]
  dplyr::count(p2, set_name, source, method, stage) %>% print()
  p2_sets <- tidy_to_setlist(p2)
  sz <- lengths(p2_sets); print(sz)
  cat("clusters below 15 (dropped at QC):",
      paste(names(sz)[sz < 15], collapse = ", "), "\n")
  lapply(p2_sets, utils::head, 10) %>% print()
  tidy_to_provenance(p2) %>% print()

  # ---- File 6 inspection: Pal-et-al_2017_Suppl4.xlsx (adult vs pubertal) -----
  f6 <- file.path(atlas_dir, "Pal-et-al_2017_Suppl4.xlsx")
  readxl::excel_sheets(f6)

  for (sh in readxl::excel_sheets(f6)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f6, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 6 review: emitted sets + provenance -----------------------------
  p4 <- mammary_dev_tidy_parts[["pal2017_suppl4"]]
  dplyr::count(p4, set_name, source, method, stage, category) %>% print()
  p4_sets <- tidy_to_setlist(p4)
  lengths(p4_sets) %>% print()              # expect 15-57, all >= 15
  lapply(p4_sets, utils::head, 8) %>% print()
  tidy_to_provenance(p4) %>% print()

  # ---- File 7 inspection: Saeki-et-al_2021_Suppl4.xlsx (integrated C1-C6) ----
  f7 <- file.path(atlas_dir, "Saeki-et-al_2021_Suppl4.xlsx")
  readxl::excel_sheets(f7)

  for (sh in readxl::excel_sheets(f7)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f7, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 7 review: emitted sets + provenance -----------------------------
  s4 <- mammary_dev_tidy_parts[["saeki_suppl4"]]
  dplyr::count(s4, set_name, source, method, stage, category) %>% print()
  s4_sets <- tidy_to_setlist(s4)
  lengths(s4_sets) %>% print()              # fgsea: expect within 15-500
  lapply(s4_sets, utils::head, 8) %>% print()
  # per-set sanity: all logFC > 0 (positive markers), FDR honoured
  s4 %>%
    dplyr::group_by(set_name) %>%
    dplyr::summarise(n = dplyr::n(),
                     min_lfc = min(logFC), max_lfc = max(logFC),
                     worst_padj = max(padj), .groups = "drop") %>%
    print(n = Inf)
  tidy_to_provenance(s4) %>% print()

  # ---- File 8 inspection: Saeki-et-al_2021_Suppl6.xlsx (scGSVA sigs) ---------
  f8 <- file.path(atlas_dir, "Saeki-et-al_2021_Suppl6.xlsx")
  readxl::excel_sheets(f8)

  for (sh in readxl::excel_sheets(f8)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f8, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 8 review: emitted sets + provenance -----------------------------
  s6 <- mammary_dev_tidy_parts[["saeki_suppl6"]]
  dplyr::count(s6, set_name, source, method, stage, category) %>% print()
  s6_sets <- tidy_to_setlist(s6)
  lengths(s6_sets) %>% print()              # gsva: expect 160/240/500/200
  lapply(s6_sets, utils::head, 12) %>% print()

  # ---- File 9 inspection: Henry-et-al_2021_Suppl1.xlsx (consensus lineage) ---
  f9 <- file.path(atlas_dir, "Henry-et-al_2021_Suppl1.xlsx")
  readxl::excel_sheets(f9)

  for (sh in readxl::excel_sheets(f9)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f9, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 9 review: emitted sets + provenance -----------------------------
  h1 <- mammary_dev_tidy_parts[["henry_suppl1"]]
  dplyr::count(h1, set_name, source, method, stage, category) %>% print()
  h1_sets <- tidy_to_setlist(h1)
  lengths(h1_sets) %>% print()              # fgsea: expect ~50-63 each
  lapply(h1_sets, utils::head, 10) %>% print()
  tidy_to_provenance(h1) %>% print()

  # ---- File 10 inspection: Henry-et-al_2021_Suppl2.xlsx (mEC clusters) -------
  f10 <- file.path(atlas_dir, "Henry-et-al_2021_Suppl2.xlsx")
  readxl::excel_sheets(f10)

  for (sh in readxl::excel_sheets(f10)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f10, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 10 review: emitted sets + provenance ----------------------------
  h2 <- mammary_dev_tidy_parts[["henry_suppl2"]]
  dplyr::count(h2, set_name, source, method, stage) %>% print(n = Inf)
  h2_sets <- tidy_to_setlist(h2)
  lengths(h2_sets) %>% print()              # fgsea: expect <= truncate_n (200)
  # per-cluster top markers (by avg_logFC) to annotate clusters -> cell states
  h2 %>%
    dplyr::group_by(set_name) %>%
    dplyr::arrange(dplyr::desc(logFC), .by_group = TRUE) %>%
    dplyr::summarise(n = dplyr::n(),
                     top = paste(utils::head(gene, 12), collapse = ", "),
                     .groups = "drop") %>%
    print(n = Inf)
  tidy_to_provenance(h2) %>% print()

  # ---- File 11 inspection: Henry-et-al_2021_Suppl5.xlsx (mNEC clusters) ------
  f11 <- file.path(atlas_dir, "Henry-et-al_2021_Suppl5.xlsx")
  readxl::excel_sheets(f11)

  for (sh in readxl::excel_sheets(f11)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f11, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 11 review: emitted sets + provenance ----------------------------
  h5 <- mammary_dev_tidy_parts[["henry_suppl5"]]
  dplyr::count(h5, set_name, source, method, stage) %>% print(n = Inf)
  h5_sets <- tidy_to_setlist(h5)
  lengths(h5_sets) %>% print()              # fgsea: expect <= truncate_n (200)
  h5 %>%
    dplyr::group_by(set_name) %>%
    dplyr::arrange(dplyr::desc(logFC), .by_group = TRUE) %>%
    dplyr::summarise(n = dplyr::n(),
                     top = paste(utils::head(gene, 12), collapse = ", "),
                     .groups = "drop") %>%
    print(n = Inf)
  tidy_to_provenance(h5) %>% print()

  # sanity: coalesce(gene, rowname) fix - no mangled dedup-suffix symbols leak.
  # Re-run File 10's mEC top-gene table; mangled names like "Fxyd31"/"Pbx11"/
  # "44348" should be GONE (now Fxyd3 / Pbx1 / Jun via the gene column).
  mammary_dev_tidy_parts[["henry_suppl2"]] %>%
    dplyr::group_by(set_name) %>%
    dplyr::arrange(dplyr::desc(logFC), .by_group = TRUE) %>%
    dplyr::summarise(top = paste(utils::head(gene, 12), collapse = ", "),
                     .groups = "drop") %>%
    print(n = Inf)

  # ---- File 12 inspection: Giraddi-et-al_2018_Suppl3.xlsx (NMF fMaSC sigs) ---
  f12 <- file.path(atlas_dir, "Giraddi-et-al_2018_Suppl3.xlsx")
  readxl::excel_sheets(f12)

  for (sh in readxl::excel_sheets(f12)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f12, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 12 review: emitted sets + provenance ----------------------------
  gi <- mammary_dev_tidy_parts[["giraddi_suppl3"]]
  dplyr::count(gi, set_name, source, method, stage, category) %>% print(n = Inf)
  gi_sets <- tidy_to_setlist(gi)
  lengths(gi_sets) %>% print()              # gsva: size-exempt
  lapply(gi_sets, utils::head, 10) %>% print()
  tidy_to_provenance(gi) %>% print()
  # spot-check: the dropped label rows ("fMaSC Signature"/"MMPr-Sig"/...) must
  # NOT appear as genes in the intersection-derived sets.
  cat("any leaked '*Sig'/'Signature' labels as genes? ",
      any(grepl("Sig$|Signature$", gi$gene)), "\n")

  # ---- File 13 inspection: Scheele-et-al_2017_Suppl1.xlsx (StemID clusters) --
  f13 <- file.path(atlas_dir, "Scheele-et-al_2017_Suppl1.xlsx")
  readxl::excel_sheets(f13)

  for (sh in readxl::excel_sheets(f13)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f13, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 13 review: emitted sets + provenance ----------------------------
  sc <- mammary_dev_tidy_parts[["scheele_suppl1"]]
  dplyr::count(sc, set_name, source, method, stage) %>% print(n = Inf)
  sc_sets <- tidy_to_setlist(sc)
  lengths(sc_sets) %>% print()              # fgsea: expect 26-182 (all 15-500)
  # per-cluster top up-genes (by FC) to annotate clusters -> cell states
  sc %>%
    dplyr::group_by(set_name) %>%
    dplyr::arrange(dplyr::desc(logFC), .by_group = TRUE) %>%
    dplyr::summarise(n = dplyr::n(),
                     top = paste(utils::head(gene, 12), collapse = ", "),
                     .groups = "drop") %>%
    print(n = Inf)
  tidy_to_provenance(sc) %>% print()

  # ---- File 14 inspection: Garcia-Sola-et-al_2021_Suppl1.xlsx (20 clusters) --
  f14 <- file.path(atlas_dir, "Garcia-Sola-et-al_2021_Suppl1.xlsx")
  readxl::excel_sheets(f14)

  for (sh in readxl::excel_sheets(f14)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f14, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 14 review: emitted sets + provenance ----------------------------
  gs1 <- mammary_dev_tidy_parts[["garciasola_suppl1"]]
  dplyr::count(gs1, set_name, source, method, stage, category) %>% print(n = Inf)
  gs1_sets <- tidy_to_setlist(gs1)
  lengths(gs1_sets) %>% print()             # fgsea: expect <= truncate_n (200)
  gs1 %>%
    dplyr::group_by(set_name) %>%
    dplyr::arrange(dplyr::desc(logFC), .by_group = TRUE) %>%
    dplyr::summarise(n = dplyr::n(),
                     top = paste(utils::head(gene, 12), collapse = ", "),
                     .groups = "drop") %>%
    print(n = Inf)
  tidy_to_provenance(gs1) %>% print()

  # ---- File 15 inspection: Garcia-Sola-et-al_2021_Suppl2.xlsx (HS trajectory) -
  f15 <- file.path(atlas_dir, "Garcia-Sola-et-al_2021_Suppl2.xlsx")
  readxl::excel_sheets(f15)                   # expect single sheet "HS_Markers"
  for (sh in readxl::excel_sheets(f15)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f15, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    cat("clusters:", paste(sort(unique(d$cluster)), collapse = ", "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 15 review: emitted sets + provenance ----------------------------
  gs2 <- mammary_dev_tidy_parts[["garciasola_suppl2"]]
  dplyr::count(gs2, set_name, source, method, stage, category) %>% print(n = Inf)
  gs2_sets <- tidy_to_setlist(gs2)
  lengths(gs2_sets) %>% print()             # fgsea: expect <= truncate_n (200)
  gs2 %>%
    dplyr::group_by(set_name) %>%
    dplyr::arrange(dplyr::desc(logFC), .by_group = TRUE) %>%
    dplyr::summarise(n = dplyr::n(),
                     top = paste(utils::head(gene, 12), collapse = ", "),
                     .groups = "drop") %>%
    print(n = Inf)
  tidy_to_provenance(gs2) %>% print()

  # ---- File 16 inspection: Garcia-Sola-et-al_2021_Suppl3.xlsx (Alv trajectory)-
  f16 <- file.path(atlas_dir, "Garcia-Sola-et-al_2021_Suppl3.xlsx")
  readxl::excel_sheets(f16)                   # expect single sheet "Alveolar_Markers"
  for (sh in readxl::excel_sheets(f16)) {
    cat("\n==== sheet:", sh, "====\n")
    d <- suppressMessages(readxl::read_excel(f16, sheet = sh))
    cat("dim:", paste(dim(d), collapse = " x "), "\n")
    cat("cols:", paste(colnames(d), collapse = " | "), "\n")
    cat("clusters:", paste(sort(unique(d$cluster)), collapse = ", "), "\n")
    print(utils::head(d, 10))
  }

  # ---- File 16 review: emitted sets + provenance ----------------------------
  gs3 <- mammary_dev_tidy_parts[["garciasola_suppl3"]]
  dplyr::count(gs3, set_name, source, method, stage, category) %>% print(n = Inf)
  gs3_sets <- tidy_to_setlist(gs3)
  lengths(gs3_sets) %>% print()             # fgsea: expect <= truncate_n (200)
  gs3 %>%
    dplyr::group_by(set_name) %>%
    dplyr::arrange(dplyr::desc(logFC), .by_group = TRUE) %>%
    dplyr::summarise(n = dplyr::n(),
                     top = paste(utils::head(gene, 12), collapse = ", "),
                     .groups = "drop") %>%
    print(n = Inf)
  tidy_to_provenance(gs3) %>% print()

  # ---- File 17 inspection: Chung-et-al_2019_Suppl3.xlsx (ATAC signatures) ----
  f17 <- file.path(atlas_dir, "Chung-et-al_2019_Suppl3.xlsx")
  readxl::excel_sheets(f17)                   # expect single "Cluster-specific signatures"
  d17 <- suppressMessages(readxl::read_excel(
    f17, sheet = "Cluster-specific signatures", col_names = FALSE))
  cat("dim:", paste(dim(d17), collapse = " x "), "\n")
  cat("row1 (title):", as.character(d17[1, 1][[1]]), "\n")
  cat("row2 (labels):", paste(as.character(unlist(d17[2, ])), collapse = " | "), "\n")
  print(utils::head(d17, 6))

  # ---- File 17 review: emitted sets + provenance ----------------------------
  ch3 <- mammary_dev_tidy_parts[["chung_suppl3"]]
  dplyr::count(ch3, set_name, source, method, stage, category) %>% print(n = Inf)
  ch3_sets <- tidy_to_setlist(ch3)
  lengths(ch3_sets) %>% print()             # gsva: kept whole, sizes 19-300
  lapply(ch3_sets, utils::head, 10) %>% print()
  tidy_to_provenance(ch3) %>% print()

  # ---- Whole-script QC: method revision + consensus -------------------------
  prov <- mammary_dev_sets_provenance

  # method tallies (expect: gsva = Gray-Suppl1 3 + Saeki_GSVA 4 + Giraddi 12 +
  # Scheele 9 + Chung 11 = 39; both = everything else among readers; consensus 3
  # tagged both). No bare "fgsea" should remain.
  dplyr::count(prov, method) %>% print()
  dplyr::count(prov, source, method) %>% print(n = Inf)

  # set count: 139 reader sets + 3 consensus + 37 signalling = 179
  cat("total sets:", nrow(prov), "\n")

  # size distribution (gsva may exceed 500; both/fgsea-style within 15-500)
  summary(prov$size_mouse) %>% print()
  prov %>% dplyr::filter(size_mouse < 15) %>% print(n = Inf)   # expect few/none

  # consensus sets: expect MG_BMYO_CONSENSUS=195, MG_LHS_CONSENSUS=253,
  # MG_LASP_CONSENSUS=222 (sizes recomputed at plan time)
  prov %>% dplyr::filter(source == "CONSENSUS") %>%
    dplyr::select(set_name, size_mouse, method, description) %>% print()
  cons <- mammary_dev_sets[grep("_CONSENSUS$", names(mammary_dev_sets))]
  # marker spot-checks. Prlr/Pgr/Cited1 carry the hormone-sensing identity via the
  # majority vote; Esr1 is force-included (1-source scRNA dropout) so it must also
  # be present in LHS now.
  c(BMYO_basal = all(c("Krt5", "Krt14", "Acta2")          %in% cons[["MG_BMYO_CONSENSUS"]]),
    LASP_alv   = all(c("Elf5", "Csn3", "Kit")             %in% cons[["MG_LASP_CONSENSUS"]]),
    LHS_hr     = all(c("Prlr", "Pgr", "Cited1", "Esr1")   %in% cons[["MG_LHS_CONSENSUS"]])) %>%
    print()

  # ---- Signalling-set review: MG_SIG_* (37 sets, 10 axes) -------------------
  sig <- mammary_dev_tidy_parts[["signalling"]]
  dplyr::count(sig, set_name, category) %>% print(n = Inf)
  dplyr::count(sig, category) %>% print(n = Inf)       # 10 axes
  sig_sets <- tidy_to_setlist(sig)
  cat("n signalling sets:", length(sig_sets), "\n")    # expect 37
  sort(lengths(sig_sets)) %>% print()                  # sizes 12-206
  cat("any NA/empty genes:", any(is.na(sig$gene) | sig$gene == ""), "\n")  # FALSE
  # membership spot-checks (canonical pathway members)
  # NB use pathway-component sets (KEGG/Reactome/PID) for component spot-checks;
  # the Hallmark "response" signatures (e.g. MG_SIG_STAT5_HALLMARK) are downstream
  # target genes and do NOT contain the pathway TFs themselves.
  c(WNT   = "Ctnnb1" %in% sig_sets[["MG_SIG_WNT_REACTOME"]],
    NOTCH = "Notch1" %in% sig_sets[["MG_SIG_NOTCH_REACTOME"]],
    PRL   = "Prlr"   %in% sig_sets[["MG_SIG_PRL_WP"]],
    STAT5 = "Stat5a" %in% sig_sets[["MG_SIG_JAKSTAT_KEGG"]],
    TGFB  = "Smad3"  %in% sig_sets[["MG_SIG_SMAD23_PID"]]) %>%
    print()

}
