# mammary_geneset_library

A mouse-native gene-set library for fgsea and GSVA. It covers mammary
development, mitochondria (MitoCarta3.0), MYC, metabolism, proliferation,
transcription-factor targets and cell death, in 986 sets across nine functional
categories, with MGI (mouse) symbols and HGNC (human) parallels. It was built
for the author's myc_mouse and mitoPPS projects.
The analysis that uses this library: https://github.com/gszabadkai/myc_oxphos_paper, https://doi.org/10.5281/zenodo.24609229.

- Release: **v1.0.1**, the first public release. Its gene sets are
  byte-identical to v1.0.
- Library content version: **v1**, the version carried in the GMT file names.

**The GMT files in `outputs/gmt/` are the deliverable.** Rebuilding them from
the inputs is optional, and several inputs cannot be distributed (see
[Rebuilding](#rebuilding-optional)).

## Using the gene sets

| File | Contents |
|---|---|
| `outputs/gmt/by_category/0N_<category>_mouse.gmt` | The nine category GMTs. Use these for analysis. |
| `outputs/gmt/mammary_mito_myc_metab_v1_mouse.gmt` | All 986 sets in one file (MGI symbols). The nine category files sum to it. |
| `outputs/gmt/human/...` | The same files with HGNC symbols. Mouse genes were mapped to human through the cached Ensembl ortholog table, keeping every human paralog (union). |
| `outputs/qc/provenance_table.csv` | One row per set: `source`, `tier`, `category_primary`, `category`, `method`, `fgsea_eligible`, `gsva_eligible`, `size_mouse`, `size_human`, `n_unmapped_to_human`, `description`, `notes` |
| `outputs/qc/*.csv`, `*.png` | Build QC: dropped small sets, Jaccard > 0.7 pairs, the Gray mito-TF shortlist, Category 7 and 9 support tables, size plots |
| `outputs/SHA256SUMS` | Checksums of all of the above |

GMT lines are tab-separated: set name, description, then genes. To load in R:

```r
sets <- fgsea::gmtPathways("outputs/gmt/by_category/02_myc_signatures_mouse.gmt")
prov <- readr::read_csv("outputs/qc/provenance_table.csv")
```

Which method each set suits:
- `fgsea_eligible` (15-500 genes; 817 sets) and `gsva_eligible` (at least 5
  genes; all 986 sets) are computed from set size. Use them to decide what each
  set can be used for.
- `method` is the builder's own tag: `both` 374, `gsva` 528, `fgsea` 84 (see
  [Known issues](#known-issues)).

## The nine categories

Every set has exactly one `category_primary`. `provenance_table.csv` gives each
set's source.

| # | Category | Sets | Prefixes | Sources |
|---|---|---|---|---|
| 01 | MitoCarta | 127 | `MITOCARTA_*` | MitoCarta3.0 mouse inventory and MitoPathways; nuclear/mtDNA OXPHOS split; apoptosis PRO/ANTI lists |
| 02 | MYC_signatures | 17 | `MYC_*` | Felsher MYC signature compendium (16) and integrative signature (1), from Sullivan et al. 2022 |
| 03 | Mammary_development | 203 | `MG_*`, `MG_*_CONSENSUS`, `MG_SIG_*`, `POMMIER_*`, `METABRIC_*` | Eight mouse mammary atlases (Henry 36, Garcia Sola 31, Gray 15, Pal 15, Giraddi 12, Chung 11, Saeki 10, Scheele 9); cross-atlas consensus (3); MSigDB signalling pathways (37); the group's METABRIC gene lists (18); Pommier et al. (6) |
| 04 | Metabolism | 103 | `METAB_*`, `GS_METAB_*` | MSigDB (39); the group's GS_metabolic compendium (64), described in Menegollo et al. 2024 |
| 05 | Proliferation | 14 | `PROLIF_*` | MSigDB (confounder controls) |
| 06 | TF_targets | 444 | `TFT_<TF>_{DOROTHEA_ABC,MSIGDB,CHIPATLAS,CHUNG}`, `TFT_<TF>_GRAY_<CTX>[_MITO]` | Gray et al. CHEA3 programmes (142) and their MitoCarta overlaps (218); DoRothEA regulons of the Chung et al. TFs (70); DoRothEA (6); ChIP-Atlas (6); MSigDB C3:TFT (2) |
| 07 | Biogenesis_discrimination | 16 | `MYC_MITO`, `CORE_MITO`, `DEVELOPMENTAL_MITO`, ... | Target unions (DoRothEA, ChIP-Atlas, MSigDB) of MYC, ESR1, E2F1 and the PGC1a axis (ESRRA, NRF1, GABPA), intersected with MitoCarta3.0 or with the METABRIC bicluster lists |
| 08 | Apoptosis | 36 | `APOP_*`, `TANG_*`, `CDC_*` | MSigDB (15); RCDdb cell-death modalities (15; Wang et al. 2024); the author's cell-death catalogue (6) |
| 09 | Biogenesis_apoptosis_intersections | 26 | `<biogenesis>_AND_<death catalogue>` | Category 7 sets and nuclear MitoCarta, crossed with MitoCarta apoptosis, RCDdb, CDC and Hallmark apoptosis sets |

How the sets were chosen is documented in `docs/`:
- `mammary_dev_sets_catalog_w_decisions_on_consensus_and_method.md`: atlas
  sets and the consensus vote.
- `Gray_et_al_developmental_TFS_selection.md`: the Gray CHEA TF lane.
- `mammary_dev_signalling.md`: the signalling axes.
- `dropped_small_sets.md`: the 40 sets removed for having fewer than 5 genes.

## Rebuilding (optional)

You don't need to rebuild to use the library. A rebuild reproduces the GMTs
only from the exact input files v1 used, and not all of them can be
distributed.

### Inputs

`data/raw/README.md` lists every input with its source, terms, checksum and
the script that reads it. `data/raw/SHA256SUMS` records all 52.

| Inputs | Files | How to get them |
|---|---|---|
| Shipped in `data/raw/` | 21 | ChIP-Atlas tables, the CC BY 4.0 atlas supplements (Pal, Saeki, Henry), Pommier lists, ortholog table, and the author's own files |
| Downloaded | 1 | MitoCarta3.0: `Rscript data/fetch_inputs.R` downloads it from the Broad Institute and verifies its checksum |
| Placed by hand | 30 (27 read by the build) | Twelve atlas supplements (Gray, Giraddi, Chung, Scheele, Garcia Sola), the 15 RCDdb cell-death lists, and three files the build does not need; `data/raw/README.md` says where to obtain each |
| From R packages | - | MSigDB 2026.1 via msigdbr 26.1.0; DoRothEA via dorothea 1.23.0 |

Then check them all:

```sh
Rscript data/check_inputs.R
```

**Hand-placed files rarely match.** Their checksums are those of the
author's copies. Most of these workbooks were copied into new workbooks or
re-saved by the author, so a file downloaded from a publisher will not match,
and may differ in layout. `data/raw/README.md` gives the layout each script
expects; a rebuild from files you assemble may differ from v1.

**Without the hand-placed files**, the build stops partway.
- R/01 to R/04, R/09 and R/11 run.
- R/05 stops at the missing RCDdb lists.
- R/06 and R/07 stop at the first missing workbook.
- R/08, R/10 and R/12 to R/14 then lack the earlier scripts' results.
- `source_all.R` stops at R/05.

### The ChIP-Atlas pin (June 2026 tables)

The six ChIP-Atlas target tables (E2f1, Esr1, Esrra, Gabpa, Myc, Nrf1; mm10,
TSS +-1 kb) are the ones R/07 downloaded on 2026-06-18. They are shipped in
`data/raw/chipatlas/` and pinned by `SHA256SUMS`, because ChIP-Atlas updates
its tables in place. R/07 reads them and never downloads a table that is
present.
- On 2026-11-21 the Esrra, Gabpa and Myc tables served upstream had changed
  (with the current Gabpa table, 4 of the 500 genes in `TFT_GABPA_CHIPATLAS`
  change); E2f1, Esr1 and Nrf1 had not.
- ChIP-Atlas now serves Ppargc1a, which returned 404 in June; v1 has no
  `TFT_PPARGC1A_CHIPATLAS`. `options(mgsl.chipatlas_download = TRUE)` lets R/07
  download absent tables, Ppargc1a included, which changes the library.

### MitoCarta3.0

`SHA256SUMS` records the file the MitoCarta3.0 page served on 2026-11-21. v1.0
was built from an earlier download whose bytes differ, but whose four sheets
read identically, so R/02 builds the same sets from either.
`data/raw/README.md` gives both checksums and the comparison, and
`data/check_inputs.R` accepts either file.

### Requirements and run

- R 4.6. v1.0.1 was verified with R 4.6.1. The input scripts need R >= 4.5.0.
- The packages attached by `R/00_setup_packages.R`, plus `Matrix` and
  `ggplot2`, which `R/12` uses.
- **msigdbr 26.1.0**, which pins MSigDB 2026.1. On first use it downloads the
  release zip from Zenodo and checks its md5.
- dorothea, for the mouse DoRothEA regulons.

From the repository root:

```sh
LC_ALL=en_US.UTF-8 Rscript -e 'source("source_all.R")'
```

Alternatively, source `R/00` to `R/14` in order in an R session. The scripts
write intermediates to `results/` (untracked) and deliverables to `outputs/`. A
full run takes under a minute once the msigdbr cache exists.

**Locale.** Gene order within each set follows the session's collation. v1 was
built under `en_US.UTF-8`; under the C locale, 66 sets come out in a different
gene order.

### Verification record

- **2026-11-21, this release.** A clean rebuild in a scratch copy of this
  repository reproduced all 30 files listed in `outputs/SHA256SUMS` byte for
  byte (SHA-256): the 20 GMTs, `provenance_table.csv`, the other QC tables
  and both QC figures. `results/` and `outputs/` were emptied first. The
  rebuild used:
  - MitoCarta3.0 downloaded by `data/fetch_inputs.R`;
  - the METABRIC gene-list CSV;
  - the author's copies of the hand-placed files.
- **2026-11-20, in the development repository.** A clean rebuild reproduced
  the v1.0 mouse GMTs and provenance table, as snapshotted in myc_mouse (commit
  `3b3d91e`) and as built in June 2026, and the human GMTs from the June 2026
  build.

## Citation

> Szabadkai G. mammary_geneset_library: mouse gene sets for mammary
> development, mitochondria, MYC and metabolism. Version v1.0.1, 2026.
> https://doi.org/10.5281/zenodo.24608994.
> Repository: https://github.com/gszabadkai/mammary_geneset_library

`CITATION.cff` has the same in machine-readable form. Please also cite the
sources of the sets you use ([Sources](#sources)).

## Licence

- **Code and documentation** (`R/`, `data/*.R`, `source_all.R`, `docs/`): MIT,
  see `LICENSE`.
- **Gene sets and tables** (`outputs/`): the compilation and the author's own
  sets (`GS_METAB_*`, `METABRIC_*`) are CC BY 4.0. Every other set keeps the
  terms of its source; `provenance_table.csv` gives each set's source, and
  `LICENSE-DATA` the terms for each source. In particular:
  - Sets from these sources are provided with attribution under their
    sources' terms, not under CC BY 4.0:
    - KEGG and BioCarta (via MSigDB);
    - DoRothEA (academic use only);
    - MitoCarta3.0;
    - RCDdb;
    - the four Felsher-laboratory MYC sets (named in LICENSE-DATA);
    - the CC BY-NC-ND supplements (Giraddi, Chung, Gray);
    - the supplements without a licence (Scheele, Garcia Sola).
  - The six `TFT_*_CHIPATLAS` sets, and the Category 7 and 9 sets built on
    them, are offered under CC BY-SA 4.0, as the LSDB Archive states that
    licence for ChIP-Atlas.
- **Third-party files in `data/raw/`** keep their own licences, listed with
  attribution lines in `data/raw/README.md`.

## Versioning

- GMT file names carry the library **content** version (`v1`). Releases:
  - `v1.0` (2026-06-20): used to finalise myc_mouse.
  - `v1.0.1` (2026-12-01): this public release, with identical gene sets.
- Any change to set content bumps the content version (v1.1, v2) and gets a
  `CHANGELOG.md` entry. A released GMT is never overwritten.

## Known issues

These are properties of the v1 content. Fixing any of them changes the
library, so the fixes wait for a content release.

- **Mixed MitoCarta universe.** The 218 `TFT_*_GRAY_*_MITO` sets use the
  1,037-gene Sheet-4 universe. `MITOCARTA_ALL` and Categories 7 and 9 use the
  full 1,140-gene inventory.
- **The `TANG_*` sets are credited to "Tang et al. 2024".** The `source`
  column of `provenance_table.csv` and the GMT descriptions read "Tang et al.
  2024 (doi:10.1016/j.csbj.2024.08.012)". That DOI is RCDdb, Wang et al. 2024
  (see [Sources](#sources)); no author is named Tang. The `TANG_` set names
  stay.
- **84 sets carry a bare `fgsea` method tag.** They come from builders that
  predate the size-aware policy (R/07 lanes 1 and 3). Use `fgsea_eligible` and
  `gsva_eligible` instead.
- **`n_unmapped_from_human` is NA for every set** in `provenance_table.csv`.
- **No GO:BP mammary-term sets.** They were deferred.
- **Errors in the docs:**
  - `docs/Gray_et_al_developmental_TFS_selection.md` cites Gray et al. Dev
    Cell 2022. The supplements come from Gray et al. 2023, Cell Reports
    42:113293.
  - `docs/mammary_dev_sets_catalog_w_decisions_on_consensus_and_method.md`
    reads HE/LE as high/low estrogen. They are high-/low-expressing clusters.
  - `docs/mammary_dev_signalling.md` still lists PTHrP, which R/06 dropped.

## Repository layout

```
R/00-14_*.R        pipeline (00 = packages and constants, 14 = export)
source_all.R       runs 00-14 in order
data/raw/          shipped inputs, README.md (all inputs, sources, terms), SHA256SUMS
data/fetch_inputs.R  downloads MitoCarta3.0 and verifies it
data/check_inputs.R  checks every input against data/raw/SHA256SUMS
outputs/gmt/       mouse and human GMTs (the deliverable)
outputs/qc/        provenance table and QC artefacts
docs/              method and decision notes
docs/history/      planning notes, prompts and handoffs from the build
CHANGELOG.md       release notes
LICENSE            MIT (code and docs)
LICENSE-DATA       terms of the gene sets
CITATION.cff       how to cite
```

## Related repositories

- **myc_mouse** (`gszabadkai/myc_mouse`, private) consumes this library. Its
  snapshot is in `data/genesets_from_library/` (commit `3b3d91e`, from v1.0).
  It is also the source of `data/raw/from_myc_mouse/` (commit `e1c469d`,
  copied 2026-05-19).
- v1.0 kept copies of five myc_mouse scripts in `docs/reference/myc_mouse/` as
  context for the conventions. They were removed in v1.0.1, and are
  byte-identical to these files at myc_mouse commit `e1c469d`:

  | Script | Path at `e1c469d` |
  |---|---|
  | `01_load_data.R` | `scripts/01_load_data.R` |
  | `08_mitoPPS_analysis.R` | `scripts/08_mitoPPS_analysis.R` (the nuclear/mtDNA OXPHOS and apoptosis PRO/ANTI conventions that R/02 follows) |
  | `09_mitoPPS_vs_fgsea_comparison.R` | `scripts/09_mitoPPS_vs_fgsea_comparison.R` |
  | `09_cell_death_pathway_summary.R` | `scripts/archive_main_pipeline/09_cell_death_pathway_summary.R` |
  | `Myc_timecourse_analysis_GS_sandbox.R` | `scripts/archive_main_pipeline/Myc_timecourse_analysis_GS_sandbox.R` |

## Sources

- MSigDB: Liberzon et al. 2015, Cell Syst 1:417,
  https://doi.org/10.1016/j.cels.2015.12.004. Subramanian et al. 2005, PNAS
  102:15545, https://doi.org/10.1073/pnas.0506580102
- MitoCarta3.0: Rath et al. 2021, Nucleic Acids Res 49:D1541,
  https://doi.org/10.1093/nar/gkaa1011
- DoRothEA: Garcia-Alonso et al. 2019, Genome Res 29:1363,
  https://doi.org/10.1101/gr.240663.118
- ChIP-Atlas: Zou et al. 2024, Nucleic Acids Res,
  https://doi.org/10.1093/nar/gkae358. Attribution: "ChIP-Atlas © Shinya Oki
  (Kyoto University)".
- RCDdb (the `TANG_*` sets): http://chenyclab.com/RCDdb. Wang et al. 2024,
  Comput Struct Biotechnol J 23:3211-3221,
  https://doi.org/10.1016/j.csbj.2024.08.012
- MYC signatures (the Felsher files): Sullivan et al. 2022, Oncogene
  41:4960-4970, https://doi.org/10.1038/s41388-022-02458-9. The integrative
  signature is the 67-gene signature of its Supplementary Table 8.
  `MYC_felsher_integrative_signature` carries 61 of these 67 genes: six were
  lost when myc_mouse converted the signature to mouse symbols, and the human
  set's 62nd gene, EIF5AL1, is a second human ortholog of mouse Eif5a.
  - `MYC_MYC_UP.V1_UP` is `MYC_UP.V1_UP` from the MSigDB oncogenic
    signatures: Bild et al. 2006, Nature 439:353-357,
    https://doi.org/10.1038/nature04296
- METABRIC: Curtis et al. 2012, Nature 486:346,
  https://doi.org/10.1038/nature10983
- Pommier et al. 2020, Nat Commun 11:3431,
  https://doi.org/10.1038/s41467-020-17249-7
- The group's metabolic compendium (`GS_METAB_*`) and the Pommier lists:
  their compilation is described in Menegollo et al. 2024, Cancer Res
  84:2911-2925, https://doi.org/10.1158/0008-5472.CAN-23-3172
- Ensembl: human-mouse orthologs from Ensembl Compara via biomaRt (release not
  recorded), https://www.ensembl.org
- Mammary atlases:
  - Pal et al. 2017, https://doi.org/10.1038/s41467-017-01560-x
  - Saeki et al. 2021, https://doi.org/10.1038/s42003-021-02201-2
  - Henry et al. 2021, https://doi.org/10.1007/s10911-021-09486-3
  - Garcia Sola et al. 2021, https://doi.org/10.1007/s10911-021-09488-1
  - Giraddi et al. 2018, https://doi.org/10.1016/j.celrep.2018.07.025
  - Chung et al. 2019, https://doi.org/10.1016/j.celrep.2019.08.089
  - Scheele et al. 2017, https://doi.org/10.1038/nature21046
  - Gray et al. 2023, https://doi.org/10.1016/j.celrep.2023.113293
- Consensus state names (BMYO/LHS/LASP) follow the Gray 2025 vocabulary,
  https://doi.org/10.1016/j.devcel.2025.06.032
