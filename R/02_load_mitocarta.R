# R/02_load_mitocarta.R
# =============================================================================
# Load Mouse MitoCarta 3.0 and emit gene sets covering the MitoCarta portion
# of the nine functional categories.
#
# UNIVERSE (2026-06-18, user decision): MITOCARTA_ALL is the FULL MitoCarta3.0
# mouse inventory (Sheet 2 "A Mouse MitoCarta3.0", 1140 genes), NOT the
# pathway-annotated union (Sheet 4 "C MitoPathways", 1037 genes). The 103
# inventory genes whose MitoPathways field is "0" (bona-fide mito proteins with
# no curated pathway, e.g. Chchd10, Mcur1, Fam162a) are emitted as a dedicated
# MITOCARTA_UNASSIGNED set and folded into MITOCARTA_ALL / NUCLEAR_ENCODED so
# the Category-7 mito universe (08_build_intersection_sets.R) is complete.
# All per-pathway, OXPHOS, and apoptosis sets remain Sheet-4 derived (the 103
# unassigned genes never join a per-pathway set, only the umbrella).
#
# Authoritative reference: myc_mouse commit e1c469d, scripts/08_mitoPPS_analysis.R
# (a copy lived in docs/reference/myc_mouse/ until v1.0.1).
# Convention applied here (lines 186-328 of that script):
#   - All mt-* genes (regex ^[Mm][Tt]-) are detected in Sheet 4.
#   - Those genes are REMOVED from every original MitoPathway and
#     collected into one umbrella MITOCARTA_OXPHOS_MT set
#     (= the reference script's "mtDNA-encoded OXPHOS subunits" pathway).
#   - The legacy Apoptosis-PRO (25 genes) and Apoptosis-ANTI (9 genes)
#     are inlined verbatim from lines 285-295 of the reference script.
#
# v1 scope: NO per-complex MITOCARTA_COMPLEX_I_NU/MT etc. splits. The
# CLAUDE.md/PLAN.md references to per-complex sets are treated as
# documentation drift, to be reconciled in a separate edit pass.
#
# Saves:
#   results/mitocarta_sets.rds            — named list of mouse-symbol vectors
#   results/mitocarta_sets_provenance.rds — tibble (set_name, source,
#                                            category_primary, category,
#                                            size_mouse, notes)
# =============================================================================

source(here::here("R", "00_setup_packages.R"))

mitocarta_path <- here::here("data", "raw", "Mouse.MitoCarta3.0.xls")
if (!file.exists(mitocarta_path)) {
  stop("MitoCarta3.0 mouse file not found at: ", mitocarta_path, "\n",
       "It is not distributed with this repository. Download it with ",
       "`Rscript data/fetch_inputs.R` (see data/raw/README.md).")
}

# Inlined constants from myc_mouse@e1c469d:scripts/08_mitoPPS_analysis.R
# -----------------------------------------------------------------------------
# Line 212 — mt-* detection
MTDNA_REGEX <- "^[Mm][Tt]-"

# Lines 285-290 — Apoptosis-PRO (25 genes)
apoptosis_pro_genes <- c(
  "Aifm1",   "Aifm3",   "Aifm2",   "Bad",      "Bak1",
  "Bax",     "Bbc3",    "Bcl2l11", "Bid",      "Bik",
  "Bnip3",   "Bnip3l",  "Bok",     "Casp3",    "Casp8",
  "Casp9",   "Cycs",    "Diablo",  "Endog",    "Htra2",
  "Ifi27",   "Pmaip1",  "Septin4", "Bcl2l13",  "Sphk2"
)

# Lines 292-295 — Apoptosis-ANTI (9 genes)
apoptosis_anti_genes <- c(
  "Bcl2", "Bcl2a1d", "Bcl2l1", "Bcl2l10", "Bcl2l2",
  "Mcl1", "Ghitm",   "Styxl1", "Chchd2"
)

# Slugify utility: "Mitochondrial central dogma > mtDNA maintenance" ->
# "MITOCHONDRIAL_CENTRAL_DOGMA_MTDNA_MAINTENANCE"
slugify <- function(x) {
  x %>%
    stringr::str_replace_all(">", " ") %>%
    stringr::str_replace_all("[^A-Za-z0-9]+", "_") %>%
    stringr::str_remove_all("^_|_$") %>%
    toupper()
}

# Verify Sheet 4 column names before reading the full sheet
# -----------------------------------------------------------------------------
sheet4_cols <- readxl::read_xls(mitocarta_path, sheet = 4, n_max = 0) %>%
  colnames()
required_cols <- c("MitoPathway", "Genes")
missing <- setdiff(required_cols, sheet4_cols)
if (length(missing) > 0) {
  stop("MitoCarta3.0 Sheet 4 missing columns: ", paste(missing, collapse = ", "))
}

hierarchy_col <- intersect(
  c("MitoPathway Hierarchy", "MitoPathways Hierarchy"),
  sheet4_cols
)[1]
if (is.na(hierarchy_col)) {
  warning("MitoCarta3.0 Sheet 4: no hierarchy column found; OXPHOS subset will use name-based fallback.")
}

# Read Sheet 4 and explode the Genes column
# -----------------------------------------------------------------------------
message("Loading MitoCarta 3.0 Sheet 4 ...")

mitocarta_sheet4 <- readxl::read_xls(mitocarta_path, sheet = 4) %>%
  dplyr::select(dplyr::all_of(c("MitoPathway", "Genes",
                                if (!is.na(hierarchy_col)) hierarchy_col))) %>%
  dplyr::filter(!is.na(MitoPathway), !is.na(Genes))

# Explode comma-separated gene list (long format: one row per pathway-gene)
gene_to_pathway <- splitstackshape::cSplit(
  mitocarta_sheet4 %>% dplyr::select(MitoPathway, Genes),
  splitCols = "Genes",
  sep       = ",",
  direction = "long"
) %>%
  dplyr::rename(Pathway = MitoPathway, Gene = Genes) %>%
  dplyr::mutate(Gene = stringr::str_trim(as.character(Gene))) %>%
  dplyr::filter(!is.na(Gene), Gene != "") %>%
  dplyr::distinct()

n_pathways_total <- dplyr::n_distinct(gene_to_pathway$Pathway)
n_genes_total    <- dplyr::n_distinct(gene_to_pathway$Gene)
message(sprintf("  %d pathways x %d unique pathway-annotated genes (%d rows)",
                n_pathways_total, n_genes_total, nrow(gene_to_pathway)))

# Read the full MitoCarta3.0 inventory (Sheet 2) for the complete gene universe
# -----------------------------------------------------------------------------
# Sheet 4 ("C MitoPathways") only covers genes assigned to a MitoPathway. The
# authoritative inventory ("A Mouse MitoCarta3.0", Sheet 2) lists all 1140 mouse
# MitoCarta genes; those with MitoPathways == "0" carry no pathway and so are
# absent from Sheet 4. We take the inventory symbols as the MitoCarta universe.
inventory_cols <- readxl::read_xls(mitocarta_path, sheet = 2, n_max = 0) %>%
  colnames()
if (!"Symbol" %in% inventory_cols) {
  stop("MitoCarta3.0 Sheet 2 missing 'Symbol' column; found: ",
       paste(inventory_cols, collapse = ", "))
}
inventory_raw <- readxl::read_xls(mitocarta_path, sheet = 2) %>%
  dplyr::pull(Symbol) %>%
  as.character() %>%
  stringr::str_trim()
inventory_genes <- sort(unique(inventory_raw[!is.na(inventory_raw) &
                                              inventory_raw != ""]))
message(sprintf("  MitoCarta3.0 inventory (Sheet 2): %d genes", length(inventory_genes)))

# Detect mt-* genes
# -----------------------------------------------------------------------------
is_mt <- stringr::str_detect(gene_to_pathway$Gene, MTDNA_REGEX)
mtdna_genes <- sort(unique(gene_to_pathway$Gene[is_mt]))
message(sprintf("  mtDNA-encoded genes detected: %d (%s)",
                length(mtdna_genes),
                paste(mtdna_genes, collapse = ", ")))

# Identify OXPHOS-tagged pathways via the hierarchy column (Level1 == "OXPHOS").
# Fallback: name-based match against ^OXPHOS or ^Complex [IVX]+
oxphos_pathway_names <- character(0)
if (!is.na(hierarchy_col)) {
  hier_df <- mitocarta_sheet4 %>%
    dplyr::select(MitoPathway, Hierarchy = dplyr::all_of(hierarchy_col)) %>%
    dplyr::filter(!is.na(Hierarchy)) %>%
    tidyr::separate(Hierarchy,
                    into = c("L1", "L2", "L3"),
                    sep  = " > ",
                    fill = "right",
                    remove = FALSE)
  oxphos_pathway_names <- hier_df %>%
    dplyr::filter(L1 == "OXPHOS") %>%
    dplyr::pull(MitoPathway) %>%
    unique()
}
if (length(oxphos_pathway_names) == 0) {
  oxphos_pathway_names <- unique(gene_to_pathway$Pathway[
    stringr::str_detect(gene_to_pathway$Pathway, "^OXPHOS|^Complex [IVX]+")
  ])
}
message(sprintf("  OXPHOS pathways: %d", length(oxphos_pathway_names)))

# Build umbrella sets
# -----------------------------------------------------------------------------
# pathway_genes = Sheet-4 union (1037); all_genes = full inventory (1140).
pathway_genes    <- sort(unique(gene_to_pathway$Gene))
all_genes        <- sort(unique(c(inventory_genes, pathway_genes)))
nuclear_encoded  <- setdiff(all_genes, mtdna_genes)

# Inventory genes with no MitoPathway assignment (MitoPathways == "0"): present
# in MitoCarta3.0 but absent from Sheet 4. Emitted as a dedicated set so they
# stay part of MITOCARTA_ALL without polluting any per-pathway set.
unassigned_genes <- sort(setdiff(all_genes, pathway_genes))
message(sprintf("  unassigned (in inventory, no MitoPathway): %d genes",
                length(unassigned_genes)))

oxphos_all_genes <- gene_to_pathway %>%
  dplyr::filter(Pathway %in% oxphos_pathway_names) %>%
  dplyr::pull(Gene) %>%
  unique()
oxphos_nu_genes  <- setdiff(oxphos_all_genes, mtdna_genes)
oxphos_mt_genes  <- intersect(oxphos_all_genes, mtdna_genes)

# Per-pathway sets, with mt-* removed universally (matches reference convention)
# -----------------------------------------------------------------------------
gene_to_pathway_nu <- gene_to_pathway %>%
  dplyr::filter(!stringr::str_detect(Gene, MTDNA_REGEX))

pathway_sets <- split(gene_to_pathway_nu$Gene, gene_to_pathway_nu$Pathway)
pathway_sets <- lapply(pathway_sets, function(g) sort(unique(g)))
names(pathway_sets) <- paste0("MITOCARTA_", slugify(names(pathway_sets)))

# Drop empty pathways (would only happen if a pathway was 100% mt-*)
pathway_sets <- pathway_sets[lengths(pathway_sets) > 0]

# Small-pathway warning (size <5 after mt-* removal) — kept, filtering is script 12
small_pw <- names(pathway_sets)[lengths(pathway_sets) < 5]
if (length(small_pw) > 0) {
  warning("MitoCarta pathways with <5 nuclear genes (kept for now): ",
          paste(small_pw, collapse = ", "))
}

# Assemble final set list
# -----------------------------------------------------------------------------
mitocarta_sets <- c(
  list(
    MITOCARTA_ALL              = all_genes,         # full inventory (1140)
    MITOCARTA_NUCLEAR_ENCODED  = nuclear_encoded,
    MITOCARTA_MTDNA_ENCODED    = mtdna_genes,
    MITOCARTA_UNASSIGNED       = unassigned_genes,  # inventory, no MitoPathway
    MITOCARTA_OXPHOS           = oxphos_nu_genes,  # default = nu (legacy semantics)
    MITOCARTA_OXPHOS_NU        = oxphos_nu_genes,
    MITOCARTA_OXPHOS_MT        = oxphos_mt_genes,
    MITOCARTA_APOPTOSIS_PRO    = apoptosis_pro_genes,
    MITOCARTA_APOPTOSIS_ANTI   = apoptosis_anti_genes
  ),
  pathway_sets
)

# Deduplicate names (defensive). The MitoCarta MitoPathways hierarchy includes a
# bare "OXPHOS" parent pathway that slugifies to MITOCARTA_OXPHOS, colliding with
# the explicit umbrella set defined above. Keep the FIRST occurrence (the
# explicit umbrella sets are listed before pathway_sets, so they win and retain
# their curated category / provenance), drop the later pathway-derived duplicate.
if (any(duplicated(names(mitocarta_sets)))) {
  dups <- unique(names(mitocarta_sets)[duplicated(names(mitocarta_sets))])
  message("  dropping ", length(dups),
          " duplicate pathway set name(s) (explicit umbrella kept): ",
          paste(dups, collapse = ", "))
  mitocarta_sets <- mitocarta_sets[!duplicated(names(mitocarta_sets))]
}

# Build provenance tibble
# -----------------------------------------------------------------------------
# Category sub-labels for the umbrella sets and the apoptosis splits.
# Pathway sets get a generic "MitoCarta pathway" category (downstream
# script 13 can refine using the hierarchy column if needed).
sub_category <- dplyr::case_when(
  names(mitocarta_sets) == "MITOCARTA_OXPHOS"          ~ "OXPHOS_nu",
  names(mitocarta_sets) == "MITOCARTA_OXPHOS_NU"       ~ "OXPHOS_nu",
  names(mitocarta_sets) == "MITOCARTA_OXPHOS_MT"       ~ "OXPHOS_mt",
  names(mitocarta_sets) == "MITOCARTA_MTDNA_ENCODED"   ~ "mtDNA_encoded",
  names(mitocarta_sets) == "MITOCARTA_NUCLEAR_ENCODED" ~ "Nuclear_encoded",
  names(mitocarta_sets) == "MITOCARTA_UNASSIGNED"      ~ "Unassigned",
  names(mitocarta_sets) == "MITOCARTA_ALL"             ~ "All",
  names(mitocarta_sets) == "MITOCARTA_APOPTOSIS_PRO"   ~ "Apoptosis_PRO|Apoptosis",
  names(mitocarta_sets) == "MITOCARTA_APOPTOSIS_ANTI"  ~ "Apoptosis_ANTI|Apoptosis",
  TRUE                                                 ~ "MitoCarta pathway"
)

mitocarta_sets_provenance <- tibble::tibble(
  set_name         = names(mitocarta_sets),
  source           = "MitoCarta3.0 (Sheet 4) + legacy convention from 08_mitoPPS_analysis.R",
  tier             = ifelse(grepl("APOPTOSIS", names(mitocarta_sets)),
                            "curated", "primary"),
  category_primary = "MitoCarta",
  category         = sub_category,
  size_mouse       = lengths(mitocarta_sets),
  notes            = dplyr::case_when(
    grepl("APOPTOSIS", names(mitocarta_sets)) ~
      "Inlined gene list from 08_mitoPPS_analysis.R lines 285-295",
    names(mitocarta_sets) == "MITOCARTA_ALL" ~
      "Full MitoCarta3.0 inventory (Sheet 2): 1140 = 1037 pathway-annotated + 103 unassigned",
    names(mitocarta_sets) == "MITOCARTA_NUCLEAR_ENCODED" ~
      "Full inventory (Sheet 2) minus 13 mt-* genes",
    names(mitocarta_sets) == "MITOCARTA_UNASSIGNED" ~
      "Inventory genes with MitoPathways == 0 (no pathway); absent from Sheet 4",
    TRUE ~
      "Built from Sheet 4 with mt-* genes removed (legacy convention)")
)

# Save
# -----------------------------------------------------------------------------
saveRDS(mitocarta_sets,            here::here("results", "mitocarta_sets.rds"))
saveRDS(mitocarta_sets_provenance, here::here("results", "mitocarta_sets_provenance.rds"))

message(sprintf("Saved %d MitoCarta sets (incl. %d umbrella + apoptosis sets)",
                length(mitocarta_sets), 9))

# === interactive sanity checks (not executed by Rscript / source()) ===
if (FALSE) {
  mc <- readRDS(here::here("results", "mitocarta_sets.rds"))
  pv <- readRDS(here::here("results", "mitocarta_sets_provenance.rds"))

  sort(lengths(mc), decreasing = TRUE) %>% head(20) %>% print()

  # Universe: MITOCARTA_ALL is the full inventory (expect 1140)
  cat("MITOCARTA_ALL (expect 1140):", length(mc$MITOCARTA_ALL), "\n")
  cat("MITOCARTA_UNASSIGNED (expect 103):", length(mc$MITOCARTA_UNASSIGNED), "\n")
  cat("ALL == NUCLEAR + MTDNA?:",
      setequal(mc$MITOCARTA_ALL,
               union(mc$MITOCARTA_NUCLEAR_ENCODED, mc$MITOCARTA_MTDNA_ENCODED)), "\n")
  # UNASSIGNED must be disjoint from every Sheet-4-derived per-pathway set
  # (the inlined APOPTOSIS_PRO/ANTI lists are excluded: they are curated, not
  # Sheet-4 pathways, so a legitimate overlap there is fine).
  pw <- mc[grepl("^MITOCARTA_", names(mc)) &
             !names(mc) %in% c("MITOCARTA_ALL", "MITOCARTA_NUCLEAR_ENCODED",
                               "MITOCARTA_UNASSIGNED",
                               "MITOCARTA_APOPTOSIS_PRO", "MITOCARTA_APOPTOSIS_ANTI")]
  cat("UNASSIGNED disjoint from pathway sets? (expect TRUE):",
      length(intersect(mc$MITOCARTA_UNASSIGNED, unique(unlist(pw)))) == 0, "\n")

  # Sanity: PRO/ANTI must be disjoint
  intersect(mc$MITOCARTA_APOPTOSIS_PRO, mc$MITOCARTA_APOPTOSIS_ANTI)

  # mt-* gene count (expect ~13 protein-coding genes — exact count
  # depends on whether mt-Rnr1/2 and mt-Tx tRNAs are present in Sheet 4)
  length(mc$MITOCARTA_OXPHOS_MT)
  head(mc$MITOCARTA_OXPHOS_MT)  # all should match ^mt-

  # Nuclear-encoded OXPHOS must not contain any mt-* gene
  any(stringr::str_detect(mc$MITOCARTA_OXPHOS_NU, "^mt-"))   # FALSE

  # Provenance summary
  dplyr::count(pv, category, tier) %>% print(n = Inf)
}
