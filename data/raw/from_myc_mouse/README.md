# Snapshot from myc_mouse project

> **Public release (v1.0.1).** Only `ortholog_table.rds`, `gene_sets_list.rds`
> and `cell_death_genes_consolidated.rds` are distributed. The other files
> listed below (`myc_signature_genesets.gmx`,
> `felsher_integrative_signature.csv`, `mitocarta_pathways.csv`, `cell-death/`)
> are not; `../README.md` says where to obtain them and gives their checksums.
> One correction to the list below: the `cell-death/` CSVs hold human symbols
> (R/05 maps them to mouse). The `cell-death/` entry, which credited them to
> "Tang et al. 2024", now names RCDdb (Wang et al. 2024).

> **Location note (2026-10-21).** The source repo has moved from a Google
> Drive folder to its own git repository (GitHub: `gszabadkai/myc_mouse`,
> private). The files in this folder are a snapshot and were not re-copied
> after the move.


Copied: 2026-05-19
Source repo: myc_mouse (then in a Google Drive folder)
Source branch: new-analysis
Source commit: e1c469d7ba27bde195de642febe86474b8156a02 (e1c469d)

> `new-analysis` has since been merged into `main` (level at `b7253f7`);
> commit `e1c469d` remains reachable from `main`.


## Contents

- `ortholog_table.rds` — biomaRt-derived human↔mouse table (Ensembl Compara,
  ortholog_one2one + ortholog_one2many). Primary orthology source for this project.
- `gene_sets_list.rds` — full gene set list from myc_mouse `01_load_data.R`.
  Only the Myc signature subset (Felsher GMX-derived + Felsher integrated) will be
  extracted in this project; MitoCarta and Hallmark portions are rebuilt fresh.
- `cell_death_genes_consolidated.rds` — curated cell death genes from GO/KEGG/
  Reactome/MSigDB, categorised by pathway (Apoptosis, CICD), Pro/Anti, mitochondrial
  vs "core". Both species ENSEMBL+symbol. Orthology done via MyGene.info +
  HomoloGene (~93%), NOT biomaRt. Do NOT remap.
- `myc_signature_genesets.gmx` — Felsher MYC compendium (original human GMX).
- `felsher_integrative_signature.csv` — Felsher integrated MYC signature.
- `mitocarta_pathways.csv` — earlier custom subset of MitoCarta pathways (legacy,
  superseded by full MitoCarta3.0 in this project but kept for reference).
- `cell-death/` — RCDdb, Wang et al. 2024 (doi:10.1016/j.csbj.2024.08.012) 15 regulated
  cell death modalities. Originally human, mouse-converted via ortholog_table.
  The `TANG_*` prefix of the sets built from them is historical: the lists were
  first credited to "Tang et al. 2024".

DO NOT modify any file in this directory. To update, re-run cp from myc_mouse.
