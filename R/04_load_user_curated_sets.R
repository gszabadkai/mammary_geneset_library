# R/04_load_user_curated_sets.R
# =============================================================================
# Load the three user-curated xlsx sources into named lists of mouse-
# symbol gene sets, with paired provenance tibbles.
#
# Sub-sections:
#   1. GS_metabolic — uses the file's own pre-mapped mouse-orthologs sheet
#                     (tagged source = "GS_metabolic (pre-mapped)"). MGI symbol
#                     casing is recovered from the sheet's mouse Ensembl IDs
#                     (the sheet stores symbols UPPERCASE); orthology unchanged.
#   2. METABRIC     — 18 bicluster / hi.cv / metab x group gene lists, read
#                     from METABRIC_bicluster_gene_lists.csv (written from the
#                     group's workbook, which is not distributed);
#                     human -> mouse via 03_ortholog_utilities.R.
#   3. Pommier      — six MaSC/LP/mL up/down sets;
#                     human -> mouse via 03_ortholog_utilities.R.
#
# Outputs:
#   results/gs_metabolic_sets.rds + _provenance
#   results/metabric_sets.rds     + _provenance
#   results/pommier_sets.rds      + _provenance
# =============================================================================

source(here::here("R", "00_setup_packages.R"))
source(here::here("R", "03_ortholog_utilities.R"))

raw_dir <- here::here("data", "raw", "user_curated")

# =============================================================================
# 1. GS_metabolic
# =============================================================================

gs_path <- file.path(raw_dir, "GS_metabolic_genes_list.xlsx")
if (!file.exists(gs_path)) stop("GS metabolic file not found: ", gs_path)

# Verify sheet names
gs_sheets <- readxl::excel_sheets(gs_path)
required_sheets <- c("human", "mouse orthologs")
missing <- setdiff(required_sheets, gs_sheets)
if (length(missing) > 0) {
  stop("GS_metabolic xlsx missing sheets: ", paste(missing, collapse = ", "))
}

# Verify "human" sheet columns
gs_human_cols <- readxl::read_excel(gs_path, sheet = "human", n_max = 0) %>%
  colnames()
human_required <- c("Gene Symbol", "Classification")
missing_h <- setdiff(human_required, gs_human_cols)
if (length(missing_h) > 0) {
  stop("GS_metabolic human sheet missing columns: ",
       paste(missing_h, collapse = ", "))
}

gs_human <- readxl::read_excel(
  gs_path,
  sheet  = "human",
  na     = c("", "NA", "N/A")
) %>%
  dplyr::transmute(
    human_symbol   = `Gene Symbol`,
    classification = Classification
  ) %>%
  dplyr::filter(!is.na(human_symbol), !is.na(classification))

# Multi-label classification — split on pipe per CLAUDE.md rule 7
gs_human_long <- gs_human %>%
  tidyr::separate_longer_delim(classification, delim = "|") %>%
  dplyr::mutate(classification = stringr::str_trim(classification)) %>%
  dplyr::filter(classification != "") %>%
  dplyr::distinct()

# The "mouse orthologs" sheet has a 2-row header: row 1 contains section
# labels ("human" / "mouse"), real data starts row 2. Read with skip=1
# and assign explicit col_names. Column layout verified during planning:
# 1: row_id, 2: human_symbol, 3: human_ensembl, 4: classification_code,
# 5: mouse_ensembl, 6: mouse_symbol, 7: mouse_gene_name
gs_mouse_raw <- readxl::read_excel(
  gs_path,
  sheet     = "mouse orthologs",
  skip      = 1,
  col_names = c("row_id", "human_symbol", "human_ensembl",
                "classification_code", "mouse_ensembl",
                "mouse_symbol", "mouse_gene_name"),
  na        = c("", "NA", "N/A")
) %>%
  dplyr::filter(
    !is.na(mouse_ensembl),
    !is.na(human_symbol),
    human_symbol != ""
  ) %>%
  dplyr::distinct(human_symbol, mouse_ensembl)

# Recover proper MGI-case mouse symbols from the sheet's mouse Ensembl IDs.
# The sheet's own mouse_symbol column is UPPERCASE (the group's TCGA export
# uppercased it: ABCA12 / MT-ND1 / GM20538), which does NOT match MGI Title-case
# symbols (Abca12 / mt-Nd1 / Gm20538) and so would break fGSEA/GSVA on mouse data
# and mouse->human export. The pre-mapped human->mouse orthology is respected
# (CLAUDE.md D3); only the CASING is fixed, by joining the mouse Ensembl IDs to
# the cached ortholog table (ensembl_gene_id -> external_gene_name). Rows whose
# Ensembl ID is absent from the table (~15%, mostly Gm*/Rik/mt-* with no 1:1
# human ortholog) are DROPPED (they are uppercase-only and unusable as-is).
ens2mgi <- .ortholog_table %>%
  dplyr::distinct(mouse_ensembl = ensembl_gene_id,
                  mouse_symbol  = external_gene_name)
.gs_n_in   <- dplyr::n_distinct(gs_mouse_raw$mouse_ensembl)
gs_mouse_mapped <- gs_mouse_raw %>%
  dplyr::inner_join(ens2mgi, by = "mouse_ensembl")
.gs_n_rec  <- dplyr::n_distinct(gs_mouse_mapped$mouse_ensembl)
message(sprintf(
  "GS_metabolic: recovered MGI casing for %d / %d mouse Ensembl IDs (dropped %d unresolved)",
  .gs_n_rec, .gs_n_in, .gs_n_in - .gs_n_rec))
gs_mouse_raw <- gs_mouse_mapped %>%
  dplyr::distinct(human_symbol, mouse_symbol)

# Join: mouse_symbol gets the (potentially multi-label) Classification from
# the human sheet via shared human_symbol.
gs_mouse_long <- gs_mouse_raw %>%
  dplyr::inner_join(gs_human_long, by = "human_symbol") %>%
  dplyr::distinct(classification, mouse_symbol)

message(sprintf(
  "GS_metabolic: %d unique classifications, %d unique mouse symbols, %d (classification x mouse) rows",
  dplyr::n_distinct(gs_mouse_long$classification),
  dplyr::n_distinct(gs_mouse_long$mouse_symbol),
  nrow(gs_mouse_long)
))

# Build sets: one per classification
gs_metabolic_sets <- split(gs_mouse_long$mouse_symbol,
                           gs_mouse_long$classification)
gs_metabolic_sets <- lapply(gs_metabolic_sets, function(g) sort(unique(g)))

# Slugify names: "ABC Transporters" -> "GS_METAB_ABC_TRANSPORTERS"
gs_slugify <- function(x) {
  x %>%
    stringr::str_replace_all("[^A-Za-z0-9]+", "_") %>%
    stringr::str_remove_all("^_|_$") %>%
    toupper()
}
names(gs_metabolic_sets) <- paste0("GS_METAB_", gs_slugify(names(gs_metabolic_sets)))

gs_metabolic_provenance <- tibble::tibble(
  set_name         = names(gs_metabolic_sets),
  source           = "GS_metabolic (pre-mapped)",
  tier             = "user_curated",
  category_primary = "Metabolism",
  category         = sub("^GS_METAB_", "", names(gs_metabolic_sets)),
  size_mouse       = lengths(gs_metabolic_sets),
  notes            = "Pre-mapped via the file's own mouse-orthologs sheet; MGI casing recovered from mouse Ensembl IDs via the ortholog table; not re-routed through human_to_mouse()"
)

saveRDS(gs_metabolic_sets,       here::here("results", "gs_metabolic_sets.rds"))
saveRDS(gs_metabolic_provenance, here::here("results", "gs_metabolic_sets_provenance.rds"))

# =============================================================================
# 2. METABRIC
# =============================================================================

# The group's workbook (METABRIC_allSampleParameters_allBiclustergenelists_
# corrected_groups2.xlsx) is not distributed: it also holds per-patient clinical
# data. Its 18 gene lists, the first column of the sheets matching mb_target_re,
# were written to this long CSV (columns list, gene) in workbook order and gene
# order, with NA, empty and duplicate symbols already dropped. Reading the CSV
# gives the same gene vectors as reading the sheets did (checked 2026-11-21).
mb_path <- file.path(raw_dir, "METABRIC_bicluster_gene_lists.csv")
if (!file.exists(mb_path)) stop("METABRIC gene-list CSV not found: ", mb_path)

mb_cols <- names(readr::read_csv(mb_path, n_max = 0, show_col_types = FALSE))
if (!identical(mb_cols, c("list", "gene"))) {
  stop("METABRIC CSV columns should be list, gene; found: ",
       paste(mb_cols, collapse = ", "))
}
mb_long <- readr::read_csv(
  mb_path,
  col_types = readr::cols(.default = readr::col_character()),
  na        = c("", "NA", "N/A")
)

mb_target_re <- "^MB[1-3]\\.(bicluster|hi\\.cv|metab)\\.group[12]$"
mb_lists     <- unique(mb_long$list)   # first-appearance order = workbook order
if (length(mb_lists) != 18 || !all(grepl(mb_target_re, mb_lists))) {
  stop("METABRIC CSV should hold the 18 MB<N>.<type>.group<G> lists; found: ",
       paste(mb_lists, collapse = ", "))
}

message(sprintf("METABRIC: %d gene lists read from %s",
                length(mb_lists), basename(mb_path)))

# Slugify list name: "MB1.bicluster.group1" -> "METABRIC_MB1_BICLUSTER_GROUP1"
mb_set_name <- function(sheet) {
  paste0("METABRIC_",
         toupper(stringr::str_replace_all(sheet, "[^A-Za-z0-9]+", "_")))
}

metabric_sets <- purrr::map(mb_lists, function(l) {
  human_syms <- unique(stats::na.omit(mb_long$gene[mb_long$list == l]))
  human_syms <- human_syms[human_syms != ""]
  if (length(human_syms) == 0) return(character(0))

  mapped <- human_to_mouse(human_syms, set_name = mb_set_name(l))
  sort(unique(mapped$mouse_symbol))
}) %>%
  stats::setNames(vapply(mb_lists, mb_set_name, character(1)))

metabric_provenance <- tibble::tibble(
  set_name         = names(metabric_sets),
  source           = "METABRIC bicluster/hi.cv/metab gene lists (group1/group2)",
  tier             = "user_curated",
  category_primary = "Mammary_development",
  category         = "Human BC subtype",
  size_mouse       = lengths(metabric_sets),
  notes            = "Human symbols mapped to mouse via 03_ortholog_utilities::human_to_mouse (one-to-many expanded)"
)

saveRDS(metabric_sets,       here::here("results", "metabric_sets.rds"))
saveRDS(metabric_provenance, here::here("results", "metabric_sets_provenance.rds"))

# =============================================================================
# 3. Pommier
# =============================================================================

po_path <- file.path(raw_dir, "Pommier_dev_genesets.xlsx")
if (!file.exists(po_path)) stop("Pommier file not found: ", po_path)

# Verify columns
po_cols_seen <- readxl::read_excel(po_path, n_max = 0) %>% colnames()
po_expected  <- c("MaSC_up", "MaSC_down", "LP_up", "LP_down", "mL_up", "mL_down")
po_missing   <- setdiff(po_expected, po_cols_seen)
if (length(po_missing) > 0) {
  stop("Pommier xlsx missing columns: ",
       paste(po_missing, collapse = ", "),
       "\n  (saw: ", paste(po_cols_seen, collapse = ", "), ")")
}

po_df <- readxl::read_excel(po_path, na = c("", "NA", "N/A")) %>%
  dplyr::select(dplyr::all_of(po_expected))

pommier_sets <- purrr::imap(po_df, function(col, name) {
  human_syms <- unique(stats::na.omit(as.character(col)))
  human_syms <- human_syms[human_syms != ""]
  if (length(human_syms) == 0) return(character(0))
  mapped <- human_to_mouse(
    human_syms,
    set_name = paste0("POMMIER_", toupper(name))
  )
  sort(unique(mapped$mouse_symbol))
})
names(pommier_sets) <- paste0("POMMIER_", toupper(names(pommier_sets)))

pommier_provenance <- tibble::tibble(
  set_name         = names(pommier_sets),
  source           = "Pommier et al. mammary developmental gene sets",
  tier             = "user_curated",
  category_primary = "Mammary_development",
  category         = "Mammary cell state",
  size_mouse       = lengths(pommier_sets),
  notes            = "Human symbols mapped to mouse via 03_ortholog_utilities::human_to_mouse (one-to-many expanded)"
)

saveRDS(pommier_sets,       here::here("results", "pommier_sets.rds"))
saveRDS(pommier_provenance, here::here("results", "pommier_sets_provenance.rds"))

message(sprintf(
  "User-curated sets saved: GS_metabolic = %d, METABRIC = %d, Pommier = %d",
  length(gs_metabolic_sets), length(metabric_sets), length(pommier_sets)
))

# === interactive sanity checks (not executed by Rscript / source()) ===
if (FALSE) {
  gs <- readRDS(here::here("results", "gs_metabolic_sets.rds"))
  mb <- readRDS(here::here("results", "metabric_sets.rds"))
  po <- readRDS(here::here("results", "pommier_sets.rds"))

  # Size distributions
  sort(lengths(gs), decreasing = TRUE) %>% head(20) %>% print()
  sort(lengths(mb)) %>% print()
  lengths(po) %>% print()

  # Provenance summary
  prov <- dplyr::bind_rows(
    readRDS(here::here("results", "gs_metabolic_sets_provenance.rds")),
    readRDS(here::here("results", "metabric_sets_provenance.rds")),
    readRDS(here::here("results", "pommier_sets_provenance.rds"))
  )
  dplyr::count(prov, category_primary, category) %>% print(n = Inf)

  # Ortholog QC: how many METABRIC/Pommier inputs were unmapped?
  qc <- readr::read_csv(
    here::here("outputs", "qc", "ortholog_mapping_report.csv"),
    show_col_types = FALSE
  )
  qc %>%
    dplyr::filter(grepl("^METABRIC_|^POMMIER_", set_name)) %>%
    dplyr::count(set_name, status) %>%
    tidyr::pivot_wider(names_from = status, values_from = n, values_fill = 0) %>%
    print(n = Inf)
}
