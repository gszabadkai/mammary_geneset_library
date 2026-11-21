# CLAUDE.md — mammary_geneset_library (v2)

Project rules and context for Claude Code.

## Project purpose

Build a versioned, modular, mouse-native `.gmt` collection plus nine
category-stratified GMTs for fGSEA across the `myc_mouse` and future
human mitoPPS projects. Consolidates and extends gene set assets already
built in `myc_mouse`, while adding mammary developmental signatures,
TF target sets, MYC × PGC1α biogenesis discrimination intersections, and
group-curated human signatures (METABRIC, Pommier, GS_metabolic).

See `docs/history/PLAN.md` for the original action list and
`docs/history/gene_set_history.md` for context on which gene sets were used
in prior myc_mouse analyses. `README.md` and `CHANGELOG.md` describe what was
actually built where they differ from these planning notes.

## Project status

This is **not** a from-scratch build. Substantial assets exist in
`data/raw/from_myc_mouse/` (snapshot from myc_mouse) and must be reused
verbatim where indicated. The original myc_mouse R scripts are at
myc_mouse commit `e1c469d` (paths listed in `README.md`, "Related
repositories") — read them there to understand the conventions, do NOT
execute them.

## Run order

Scripts numbered 00–14 in `R/`. Each writes `.rds` intermediates to
`results/`; final GMTs are written to `outputs/gmt/` by `14_export_gmts.R`
(master GMT + nine category GMTs + parallel human-symbol versions).

## Dependencies

All packages declared in `R/00_setup_packages.R`. Sourced from every other
script via `source(here::here("R", "00_setup_packages.R"))`. Do not load
packages individually in numbered scripts.

## Development workflow (Positron + Claude Code)

This project is developed with Claude Code running in the Positron
integrated terminal and R code executed interactively in Positron itself.

**Division of labour:**
- Claude Code writes and edits R scripts in `R/`.
- The user sources scripts interactively in Positron via
  `source(here::here("R", "0X_script.R"))` and inspects intermediate
  objects in Positron's variable explorer.
- Claude Code does NOT auto-run `Rscript R/0X_script.R` to validate full
  pipelines. The user runs scripts in Positron and reports back any
  errors or unexpected results to Claude Code in the terminal pane.
- Exceptions: Claude Code may run quick `Rscript` one-liners to inspect a
  file (e.g. column names of an xlsx), to check that a script parses, or
  to run isolated utility functions — but does not execute the numbered
  pipeline scripts end-to-end.

**Session conventions:**
- A single warm R session in Positron, with `00_setup_packages.R`
  sourced once at startup.
- All scripts use `here::here()` for paths.
- When Claude Code edits a script that is open in Positron, the user
  should reload the file (Positron prompts automatically) before
  re-sourcing.

## Script structure: interactive sandbox blocks

Every numbered script should end with an interactive sandbox block:

```r
# === interactive sanity checks (not executed by Rscript / source()) ===
if (FALSE) {
  res <- readRDS(here::here("results", "..."))
  sort(lengths(res), decreasing = TRUE) |> head(20)
}
```

`source()` / `Rscript` skip the body because `FALSE` evaluates falsy;
Positron's Ctrl/Cmd+Enter sends individual lines to the console, bypassing
the `if` wrapper. Net effect: dormant in batch, live in interactive
exploration. Better than commented code — stays valid R, syntax
highlighting / autocomplete / linter all work.

## R coding rules (enforced — same as `myc_mouse`)

1. Never use `print(n=X)` after `head()` — use `head(X) %>% print()` or
   `tibble %>% print(n=X)` separately.
2. Always use `dplyr::count()` explicitly — never bare `count()`.
3. ASCII-only strings.
4. Use explicit `dplyr::`, `tidyr::`, `readr::` namespacing throughout.
5. Non-UTF-8 CSVs: `read_csv(..., locale = locale(encoding = "latin1"))`.
6. Verify column names before renaming with
   `names(readr::read_csv(path, n_max = 0))` or
   `readxl::read_excel(path, n_max = 0) |> names()`.
7. Multi-label columns: `tidyr::separate_longer_delim(col, delim = "|")`.
8. Treat string `"N/A"` and `"NA"` as missing when reading user-curated
   xlsx: `read_excel(path, na = c("", "NA", "N/A"))`.

## Prior assets from myc_mouse (in `data/raw/from_myc_mouse/`)

These are authoritative inputs — copy in, never modify, never regenerate.
See `data/raw/from_myc_mouse/README.md` for source paths and copy date. The
public repository ships only `ortholog_table.rds`, `gene_sets_list.rds` and
`cell_death_genes_consolidated.rds`; `data/raw/README.md` says where to obtain
the others.

| File | Use in this project |
|---|---|
| `ortholog_table.rds` | Primary biomaRt-derived ortholog table. Loaded by `03_ortholog_utilities.R`. |
| `gene_sets_list.rds` | Extract ONLY the `MYC_*` entries (Felsher GMX-derived + Felsher integrated). MitoCarta and Hallmark portions are regenerated from scratch. Done in `05_load_myc_mouse_assets.R`. |
| `cell_death_genes_consolidated.rds` | Curated cell death catalog. **Orthology done via MyGene.info + HomoloGene (~93%) — do NOT remap.** Loaded in `05_load_myc_mouse_assets.R`. Produces `CDC_*` sets. |
| `cell-death/*.csv` | Tang et al 2024 (doi:10.1016/j.csbj.2024.08.012) 15 cell death modalities. Already mouse symbols (converted via ortholog_table). Loaded in `05_load_myc_mouse_assets.R`. Produces `TANG_*` sets. |
| `myc_signature_genesets.gmx` | Felsher MYC compendium original. Re-orthologate to mouse via `03_ortholog_utilities.R` and cross-check vs gene_sets_list.rds. |
| `felsher_integrative_signature.csv` | Felsher integrated signature. Cross-check vs gene_sets_list.rds. |
| `mitocarta_pathways.csv` | Legacy custom MitoCarta subset — reference only; v1 uses full MitoCarta3.0. |

**Critical preservation:** the MitoCarta modifications in
`08_mitoPPS_analysis.R` must be preserved exactly:
- mtDNA-encoded OXPHOS separated from nuclear (`MITOCARTA_OXPHOS_NU` vs
  `MITOCARTA_OXPHOS_MT`).
- Per-complex nu/mt split: `MITOCARTA_COMPLEX_I_NU`, `MITOCARTA_COMPLEX_I_MT`,
  …, `MITOCARTA_COMPLEX_V_NU`, `MITOCARTA_COMPLEX_V_MT`. (Complex II has no
  mtDNA-encoded subunits.)
- `MITOCARTA_APOPTOSIS_PRO` and `MITOCARTA_APOPTOSIS_ANTI` splits.

`02_load_mitocarta.R` must read and follow the conventions in
`scripts/08_mitoPPS_analysis.R` at myc_mouse commit `e1c469d`. If conflict arises
between regenerated and existing, the existing script wins.

## Ortholog mapping

Bidirectional, centralised in `R/03_ortholog_utilities.R`.

**Primary source:** the biomaRt-derived ortholog table snapshotted from
myc_mouse at `data/raw/from_myc_mouse/ortholog_table.rds` (Ensembl Compara,
`ortholog_one2one` + `ortholog_one2many`). Reuse — do NOT rebuild unless
file is missing.

**Implementation:**
- `human_to_mouse(genes, expand_one_to_many = TRUE)`: returns tibble
  `{human_symbol, mouse_symbol, orthology_type}`. **Default expands
  one-to-many** — every mouse paralog of a human gene is included in the
  output set. Use `dplyr::inner_join` on the cached table; NEVER use
  `deframe()` + named-vector lookup (silently picks one paralog).
- `mouse_to_human(genes, collapse_many_to_one = "union")`: reverse.
- Every call appends to `outputs/qc/ortholog_mapping_report.csv` with
  columns `set_name`, `direction`, `input_gene`, `output_gene`,
  `orthology_type`, `status`.
- Script ends with a unit test in an `if (FALSE)` block:
  asserts a known one-to-many human gene returns ≥ 2 mouse symbols.

**Exceptions — do NOT remap:**
1. `GS_metabolic_genes_list.xlsx` has its own `mouse orthologs` sheet from
   the group's prior TCGA work. Tag provenance
   `source = "GS_metabolic (pre-mapped)"`.
2. `cell_death_genes_consolidated.rds` uses MyGene.info + HomoloGene
   (~93% mapping). Tag `orthology = "MyGene+HomoloGene"`.

**Sandbox-only:** `babelgene::orthologs()` and `orthogene` for spot-checks
of the biomaRt table on a subset of genes. Not in production pipeline.

## User-curated input files (`data/raw/user_curated/`)

1. **`GS_metabolic_genes_list.xlsx`** — `human` sheet (long-format,
   Gene Symbol × Classification, ~65k rows) + `mouse orthologs` sheet
   (~2.8k mapped). Literal `"N/A"` = missing. Generates `GS_METAB_*` sets.

2. **`METABRIC_bicluster_gene_lists.csv`** — the 18 gene lists (columns
   `list`, `gene`) written from the 18 sheets of the group's workbook
   `METABRIC_allSampleParameters_allBiclustergenelists_corrected_groups2.xlsx`
   that match `^MB[1-3]\.(bicluster|hi\.cv|metab)\.group[12]$`. The workbook
   is not distributed (its `allSampleParameters` sheet holds per-patient
   clinical data). Generates `METABRIC_MB<N>_<TYPE>_GROUP<G>` sets after
   human → mouse.

3. **`Pommier_dev_genesets.xlsx`** — one sheet, six columns
   (`MaSC_up/down`, `LP_up/down`, `mL_up/down`). Drop string `"NA"` cells.
   Generates `POMMIER_*` sets after human → mouse.

## Nine functional categories (output structure)

Every set has exactly one `Category_Primary`:

1. **`MitoCarta`** — MitoCarta3.0 with nu/mt splits.
2. **`MYC_signatures`** — Hallmark MYC, C2 MYC, Felsher GMX + integrated.
3. **`Mammary_development`** — GO mammary, Pal/Bach/Giraddi/Pommier,
   EGFR/IGF/hormone signalling, METABRIC.
4. **`Metabolism`** — MSigDB metabolism + GS_metabolic.
5. **`Proliferation`** — Hallmark E2F/G2M/etc. (confounder controls).
6. **`TF_targets`** — NRF1/GABPA/ESRRA/PPARGC1A/MYC.
7. **`Biogenesis_discrimination`** — TF ∩ MitoCarta intersections that
   discriminate PGC1α-driven from MYC-driven mitochondrial biogenesis.
8. **`Apoptosis`** — MitoCarta Pro/Anti, Tang Apoptosis +14 other
   modalities, CDC consolidated, Hallmark APOPTOSIS.
9. **`Biogenesis_apoptosis_intersections`** — Category 7 ∩ Category 8.

The `Category` (finer) field gives sub-grouping (e.g. `Category =
"OXPHOS_nu"` within `Category_Primary = "MitoCarta"`). Pipe-delimited
when a set legitimately belongs to multiple sub-categories.

## Naming conventions

- `MITOCARTA_*` — MitoCarta3.0-derived.
- `MG_*` — mouse mammary developmental signatures (Pal/Bach/Giraddi/Sun).
- `POMMIER_*` — Pommier mammary cell-state signatures.
- `METABRIC_*` — METABRIC breast cancer mitochondrial subtype signatures.
- `GS_METAB_*` — group's curated metabolic gene compendium.
- `METAB_*` — MSigDB-derived granular metabolism.
- `HALLMARK_*` — Hallmark sets (kept as-is).
- `MYC_*`, `NRF1_*`, `GABPA_*`, `ESRRA_*`, `PPARGC1A_*` — TF target sets.
- `<TF>_MITOCARTA_TARGETS` — intersection sets.
- `MYC_FELSHER_*` — Felsher MYC signatures.
- `TANG_*` — Tang 2024 cell death modalities.
- `CDC_*` — cell_death_consolidated-derived sets.
- `_CONSENSUS` / `_UNION` — sets derived from multiple sources.

## Output conventions

- `.rds` intermediates per script in `results/`.
- Figures: `outputs/qc/*.png` at 300 dpi, 16:9 default.
- Master GMT: `outputs/gmt/mammary_mito_myc_metab_v<N>_mouse.gmt`.
- Category GMTs: `outputs/gmt/by_category/0N_<category>_mouse.gmt`.
- Human-symbol parallels: `outputs/gmt/human/` (same naming).
- Provenance: `outputs/qc/provenance_table.csv` (one row per set:
  set_name, source, tier, category_primary, category, size_mouse,
  size_human, n_unmapped_to_human, n_unmapped_from_human, notes).
- Ortholog QC: `outputs/qc/ortholog_mapping_report.csv` (every call appends).

## Identifier convention

- Mouse: MGI symbols (e.g. *Myc*, *Ppargc1a*, *mt-Co1*).
- Human export: HGNC symbols via one-to-one ortholog mapping (record
  unmapped per set in provenance).

## Versioning

- Tag releases `v1`, `v1.1`, `v2`, ... with `CHANGELOG.md`.
- Never overwrite. Bump version.
- `myc_mouse` should pin a specific version path.

## Branch hygiene

- `main` = stable releases.
- `dev` = active development.
- Use `git mv` (not bare `mv`) when relocating scripts.
- `git diff --name-status` (M/A/D/R codes) for branch comparison.
