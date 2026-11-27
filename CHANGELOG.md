# CHANGELOG

## v1.0.1 - 2026-11-21, released 2026-12-01 (first public release; library content unchanged)

The library content is identical to v1.0. GMT file names keep the content
version `v1`. The "v1" entry below is the release tagged `v1.0`. This
repository starts a new git history; the development repository stays private.

### Public release (2026-11-21)
- **Inputs not redistributed.** Inputs whose terms do not allow redistribution
  are no longer included. `data/raw/README.md` lists each with its source,
  terms, expected layout and checksum.
  - MitoCarta3.0 is downloaded by the new `data/fetch_inputs.R`, which keeps
    the file only if it matches `data/raw/SHA256SUMS`. `SHA256SUMS` now records
    the file the MitoCarta3.0 page serves (`07a366...`). v1.0 used a copy with
    checksum `c9fe7e...`, whose four sheets read identically.
  - Placed by hand and checked by the new `data/check_inputs.R`:
    - twelve atlas supplements: Gray 2023 Suppl1-5, Giraddi 2018 Suppl3,
      Chung 2019 Suppl2-3, Scheele 2017 Suppl1, Garcia Sola 2021 Suppl1-3;
    - the 15 RCDdb cell-death lists;
    - three files the build does not read: the Felsher GMX and integrative
      signature, and the legacy `mitocarta_pathways.csv`.
- **METABRIC.** The group's workbook, which also held per-patient clinical data,
  is replaced by `data/raw/user_curated/METABRIC_bicluster_gene_lists.csv`,
  the 18 gene lists R/04 reads. R/04 now reads the CSV.
- **Kept:**
  - the six ChIP-Atlas tables (CC BY 4.0), as the June 2026 pin;
  - the CC BY 4.0 supplements (Pal 2017, Saeki 2021, Henry 2021) and the
    Pommier lists;
  - the ortholog table, `gene_sets_list.rds`,
    `cell_death_genes_consolidated.rds` and `GS_metabolic_genes_list.xlsx`.
- **Scripts and repository files:**
  - R/02, R/05, R/06 and R/07 say where to get a missing input.
  - `.gitignore` keeps the non-distributable inputs out of git.
- **Documentation and licences:**
  - `LICENSE-DATA` added: the compilation and the author's own sets are CC BY
    4.0; every other set keeps its source's terms.
  - `CITATION.cff` added.
  - `README.md` and `data/raw/README.md` rewritten.
  - Local paths replaced in `docs/history/gene_set_history.md` and
    `data/raw/from_myc_mouse/README.md`.
- **Verified.** A clean rebuild in a scratch copy of this repository
  reproduced all 30 files in `outputs/SHA256SUMS` byte for byte, including
  both QC figures. It used the downloaded MitoCarta3.0, the METABRIC CSV and
  the author's copies of the hand-placed files.

### Repository tidy (2026-11-20, in the development repository)

A clean rebuild, with `results/` and `outputs/` emptied first, reproduced all
10 mouse GMTs, all 10 human GMTs and `outputs/qc/provenance_table.csv` byte for
byte (SHA-256) against the v1.0 copies.

#### Reproducibility
- Committed every input the build reads (this public repository ships only
  those that may be redistributed; see above):
  - the 21 atlas supplements in `data/raw/mammary_dev_atlases/`;
  - the 6 ChIP-Atlas tables in `data/raw/chipatlas/`.

  Both were git-ignored before, so a fresh clone could not build. The bytes are
  in `data/raw/SHA256SUMS`; sources and terms are in `data/raw/README.md`.
- R/07: pinned two v1.0 behaviours that a plain re-run no longer reproduced.
  Neither changes the output.
  - The Gray CHEA mito-overlap lane uses the 1037-gene Sheet-4 MitoCarta
    universe, as v1.0 did.
  - The ChIP-Atlas lane never downloads during a build. Upstream has since
    updated Myc, Esrra and Gabpa and added Ppargc1a.
- R/14 no longer rewrites `CHANGELOG.md`.
- `outputs/gmt/` and `outputs/qc/` are now tracked, with `outputs/SHA256SUMS`.
  The old `.gitignore` re-include never took effect. The append-only
  `ortholog_mapping_report.csv` stays untracked.
- The QC CSVs are identical to the v1.0 build. The two QC PNGs differ in bytes
  only: they are re-renderings of the same data.

#### Repository
- `README.md` rewritten. `LICENSE` added: MIT, covering code and docs only;
  third-party data keeps its own terms.
- Planning and build-history notes moved to `docs/history/`.
- The duplicate literature table removed from the root.
- The copies of myc_mouse scripts in `docs/reference/myc_mouse/` removed. They
  are byte-identical at myc_mouse commit `e1c469d`; `README.md` lists the
  paths.
- Taken from dev:
  - location banners (`a3aa0f7`);
  - the 2026-10-21 handoff (`447992e`);
  - the rename of `docs/mammary_dev_signalling` to `.md`.
- Not taken from dev: `output_tree.txt` (`8378ac3`) and the R/10 change in
  `e2b9965`.

## v1 - 2026-06-19

First versioned release of the mammary / mito / MYC / metabolism gene set library: 986 mouse-native sets across 9 categories, plus human-symbol parallels.

### Categories
- TF_targets: 444 sets
- Mammary_development: 203 sets
- MitoCarta: 127 sets
- Metabolism: 103 sets
- Apoptosis: 36 sets
- Biogenesis_apoptosis_intersections: 26 sets
- MYC_signatures: 17 sets
- Biogenesis_discrimination: 16 sets
- Proliferation: 14 sets

### Build decisions
- Size policy: hard-drop < 5 genes; size-aware method tag (>=15 both / 5-14 gsva);
  GSVA upper-bound-exempt. fGSEA window 15-500 captured as fgsea_eligible.
- Category 9 (Biogenesis_apoptosis_intersections): pruned 4 redundant MITO_NU
  intersections that exactly duplicated existing MitoCarta/CDC sets (Jaccard QC).
- MitoCarta: full MitoCarta3.0 inventory (1140) for MITOCARTA_ALL; OXPHOS umbrella
  de-duplicated.
- NO merge with the superseded myc_mouse gene_sets_final_annotated.csv (generic
  MSigDB; replaced by the curated scRNA-seq atlas / genelist approach here).
- Human export: mouse -> human via cached biomaRt orthologs (union of paralogs).

