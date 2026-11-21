# R/03_ortholog_utilities.R
# =============================================================================
# Central bidirectional human <-> mouse ortholog mapping utility.
#
# Loads the cached biomaRt-derived table from
# data/raw/from_myc_mouse/ortholog_table.rds (the project's
# reproducibility anchor; never silently rebuilt at runtime).
#
# Exposes two functions:
#   human_to_mouse(genes, set_name, expand_one_to_many = TRUE)
#     Default expands one-to-many so every mouse paralog of a human
#     gene flows into the resulting set. Uses dplyr::inner_join — NOT
#     deframe() + named-vector lookup (which silently picks one paralog
#     per human gene, as the legacy reference script 01_load_data.R did).
#
#   mouse_to_human(genes, set_name, collapse_many_to_one = "union")
#     Reverse direction. "union" keeps every matched human ortholog.
#
# Side effect: every call appends per-gene rows to
# outputs/qc/ortholog_mapping_report.csv with columns
# set_name, direction, input_gene, output_gene, orthology_type, status.
# =============================================================================

source(here::here("R", "00_setup_packages.R"))

# Load the cached ortholog table
# -----------------------------------------------------------------------------
.ortholog_cache_path <- here::here("data", "raw", "from_myc_mouse",
                                   "ortholog_table.rds")
if (!file.exists(.ortholog_cache_path)) {
  stop(
    "Cached ortholog table not found at: ", .ortholog_cache_path, "\n",
    "This file is the project's reproducibility anchor and must be\n",
    "present in the snapshot. Refusing to silently rebuild via biomaRt.\n",
    "Re-copy from myc_mouse following data/raw/from_myc_mouse/README.md."
  )
}

.ortholog_table <- readRDS(.ortholog_cache_path) %>%
  dplyr::filter(
    !is.na(external_gene_name),
    !is.na(hsapiens_homolog_associated_gene_name),
    external_gene_name != "",
    hsapiens_homolog_associated_gene_name != "",
    hsapiens_homolog_orthology_type %in% c("ortholog_one2one", "ortholog_one2many")
  )

message(sprintf(
  "ortholog_utilities: loaded %d rows (%d one2one + %d one2many)",
  nrow(.ortholog_table),
  sum(.ortholog_table$hsapiens_homolog_orthology_type == "ortholog_one2one"),
  sum(.ortholog_table$hsapiens_homolog_orthology_type == "ortholog_one2many")
))

# QC append helper
# -----------------------------------------------------------------------------
.qc_path <- here::here("outputs", "qc", "ortholog_mapping_report.csv")

.append_qc <- function(df) {
  # df columns: set_name, direction, input_gene, output_gene,
  #             orthology_type, status
  dir.create(dirname(.qc_path), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(
    df,
    .qc_path,
    append = file.exists(.qc_path),
    col_names = !file.exists(.qc_path)
  )
}

# human_to_mouse
# -----------------------------------------------------------------------------
human_to_mouse <- function(genes,
                           set_name = NA_character_,
                           expand_one_to_many = TRUE) {
  if (length(genes) == 0) {
    return(tibble::tibble(
      human_symbol    = character(0),
      mouse_symbol    = character(0),
      orthology_type  = character(0)
    ))
  }
  input_genes <- unique(as.character(genes))

  mapped <- tibble::tibble(human_symbol = input_genes) %>%
    dplyr::inner_join(
      .ortholog_table %>%
        dplyr::select(
          human_symbol   = hsapiens_homolog_associated_gene_name,
          mouse_symbol   = external_gene_name,
          orthology_type = hsapiens_homolog_orthology_type
        ),
      by = "human_symbol",
      relationship = "many-to-many"
    )

  if (!expand_one_to_many) {
    # Collapse one-to-many to a single mouse paralog (first by alpha order)
    mapped <- mapped %>%
      dplyr::group_by(human_symbol) %>%
      dplyr::arrange(mouse_symbol, .by_group = TRUE) %>%
      dplyr::slice(1) %>%
      dplyr::ungroup()
  }

  # QC append (mapped + unmapped)
  unmapped <- setdiff(input_genes, mapped$human_symbol)
  qc_rows <- dplyr::bind_rows(
    mapped %>%
      dplyr::transmute(
        set_name       = set_name,
        direction      = "human_to_mouse",
        input_gene     = human_symbol,
        output_gene    = mouse_symbol,
        orthology_type = orthology_type,
        status         = "mapped"
      ),
    if (length(unmapped) > 0)
      tibble::tibble(
        set_name       = set_name,
        direction      = "human_to_mouse",
        input_gene     = unmapped,
        output_gene    = NA_character_,
        orthology_type = NA_character_,
        status         = "unmapped"
      ) else NULL
  )
  if (nrow(qc_rows) > 0) .append_qc(qc_rows)

  mapped
}

# mouse_to_human
# -----------------------------------------------------------------------------
mouse_to_human <- function(genes,
                           set_name = NA_character_,
                           collapse_many_to_one = c("union", "first")) {
  collapse_many_to_one <- match.arg(collapse_many_to_one)

  if (length(genes) == 0) {
    return(tibble::tibble(
      mouse_symbol    = character(0),
      human_symbol    = character(0),
      orthology_type  = character(0)
    ))
  }
  input_genes <- unique(as.character(genes))

  mapped <- tibble::tibble(mouse_symbol = input_genes) %>%
    dplyr::inner_join(
      .ortholog_table %>%
        dplyr::select(
          mouse_symbol   = external_gene_name,
          human_symbol   = hsapiens_homolog_associated_gene_name,
          orthology_type = hsapiens_homolog_orthology_type
        ),
      by = "mouse_symbol",
      relationship = "many-to-many"
    )

  if (collapse_many_to_one == "first") {
    mapped <- mapped %>%
      dplyr::group_by(mouse_symbol) %>%
      dplyr::arrange(human_symbol, .by_group = TRUE) %>%
      dplyr::slice(1) %>%
      dplyr::ungroup()
  }

  unmapped <- setdiff(input_genes, mapped$mouse_symbol)
  qc_rows <- dplyr::bind_rows(
    mapped %>%
      dplyr::transmute(
        set_name       = set_name,
        direction      = "mouse_to_human",
        input_gene     = mouse_symbol,
        output_gene    = human_symbol,
        orthology_type = orthology_type,
        status         = "mapped"
      ),
    if (length(unmapped) > 0)
      tibble::tibble(
        set_name       = set_name,
        direction      = "mouse_to_human",
        input_gene     = unmapped,
        output_gene    = NA_character_,
        orthology_type = NA_character_,
        status         = "unmapped"
      ) else NULL
  )
  if (nrow(qc_rows) > 0) .append_qc(qc_rows)

  mapped
}

message("ortholog_utilities: human_to_mouse() and mouse_to_human() defined")

# === interactive sanity checks (not executed by Rscript / source()) ===
if (FALSE) {
  # Unit test — known one-to-many human gene (mammary lactogenic family;
  # 26 mouse paralogs in the cached table: Prl, Prl2a1, Prl2b1, ..., Prl8a9)
  prl_map <- human_to_mouse("PRL", set_name = "unit_test_PRL")
  stopifnot("human_to_mouse(PRL) returned <2 mouse symbols" =
              nrow(prl_map) >= 2)
  print(prl_map)

  # Reverse direction unit test
  prl_back <- mouse_to_human(
    c("Prl", "Prl8a8"),
    set_name = "unit_test_Prl_reverse"
  )
  stopifnot("mouse_to_human did not recover PRL" =
              "PRL" %in% prl_back$human_symbol)
  print(prl_back)

  # Unmapped behaviour — synthetic non-gene
  hm <- human_to_mouse(c("MYC", "NOT_A_REAL_GENE_ZZZ"),
                       set_name = "unit_test_unmapped")
  print(hm)

  # Inspect the QC report tail
  utils::tail(
    readr::read_csv(here::here("outputs", "qc", "ortholog_mapping_report.csv"),
                    show_col_types = FALSE),
    n = 10
  ) %>% print()

  # Sandbox-only cross-check against babelgene (NOT in production pipeline)
  if (requireNamespace("babelgene", quietly = TRUE)) {
    babel_prl <- babelgene::orthologs(
      genes   = "PRL",
      species = "mouse",
      human   = TRUE
    )
    print(babel_prl)
  }
}
