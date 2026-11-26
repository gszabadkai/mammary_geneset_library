# data/raw - build inputs, sources and terms

This folder holds the inputs that `R/00`-`R/14` read to build the library. The
built gene sets in `outputs/` are the deliverable; rebuilding them is optional.

Not every input may be redistributed, so not every input is here:

| Inputs | Files | How to get them |
|---|---|---|
| [Shipped](#shipped-files-and-attribution) | 21 | in this folder |
| [Downloaded](#downloaded-mitocarta30) | 1 | `Rscript data/fetch_inputs.R` |
| [Placed by hand](#not-distributed-place-by-hand) | 30, of which the build reads 27 | from their sources; see below |

`SHA256SUMS` lists all 52 inputs, shipped or not, with the checksums of the
files v1 was built from (MitoCarta3.0 is the one exception; see its section).
Two scripts, base R only (R >= 4.5.0), run from anywhere in the repository:

```sh
Rscript data/fetch_inputs.R   # downloads MitoCarta3.0 and verifies it
Rscript data/check_inputs.R   # checks every input against SHA256SUMS
```

`check_inputs.R` reports each file as OK, MISSING or MISMATCH, with the script
that reads it. Rebuild with `LC_ALL=en_US.UTF-8 Rscript -e 'source("source_all.R")'`
from the repository root once it reports every input the build reads as OK.

Terms were checked on 2026-11-20 and quoted from the URLs given; ChIP-Atlas and
MitoCarta were re-checked on 2026-11-21. The RCDdb terms were added after the
v1.0.1 release. "PMC metadata" means the licence
field PubMed Central returns for the article. None of the pages read says
whether an article's licence also covers its supplementary files.
`LICENSE-DATA` sets out the terms of the gene sets built from these inputs.

## Shipped files and attribution

| File(s) | Read by | Source and attribution | Terms | Changes |
|---|---|---|---|---|
| `chipatlas/{E2f1,Esr1,Esrra,Gabpa,Myc,Nrf1}.1.tsv` | R/07 lane 1, then R/08 | ChIP-Atlas, Shinya Oki (Kyoto University). mm10 target genes within TSS +-1 kb, `https://chip-atlas.dbcls.jp/data/mm10/target/<TF>.1.tsv`, downloaded by R/07 on 2026-06-18. Zou et al. 2024, Nucleic Acids Res, https://doi.org/10.1093/nar/gkae358 | CC BY 4.0: "All data and analysis tools provided by ChIP-Atlas are licensed under CC-BY 4.0" (https://chip-atlas.org/). The LSDB Archive states CC BY-SA 4.0, with the attribution "ChIP-Atlas © Shinya Oki (Kyoto University) licensed under CC Attribution-Share Alike 4.0 International" (https://dbarchive.biosciencedbc.jp/en/chip-atlas/lic.html). | none. These are the June 2026 tables that v1 pins; see below. |
| `mammary_dev_atlases/Pal-et-al_2017_Suppl{2,3,4}.xlsx` | R/06 | Pal B et al. 2017, Nat Commun 8:1627, https://doi.org/10.1038/s41467-017-01560-x. Supplementary Tables 2-4. © The Author(s) 2017 | CC BY 4.0 (PMC metadata, PMC5696379) | Suppl2 and Suppl3 are new workbooks the tables were copied into; Suppl4 was re-saved (May 2026). |
| `mammary_dev_atlases/Saeki-et-al_2021_Suppl{4,5,6}.xlsx` | R/06 (Suppl5 is not read) | Saeki K et al. 2021, Commun Biol 4:660, https://doi.org/10.1038/s42003-021-02201-2. Supplementary Data 4-6 | CC BY 4.0 (PMC metadata, PMC8172904) | Each copied into a new single-sheet workbook (May 2026). |
| `mammary_dev_atlases/Henry-et-al_2021_Suppl{1,2,5}.xlsx` | R/06 | Henry S et al. 2021, J Mammary Gland Biol Neoplasia 26:43, https://doi.org/10.1007/s10911-021-09486-3. Supplementary Files S1, S2, S5 | CC BY 4.0 (PMC metadata, PMC8217035) | none: the publisher's files |
| `user_curated/Pommier_dev_genesets.xlsx` | R/04 | MaSC, LP and mL up- and down-regulated genes (human symbols) from Pommier RM et al. 2020, Nat Commun 11:3431, https://doi.org/10.1038/s41467-020-17249-7 | CC BY 4.0 (PMC metadata, PMC7347884) | The six lists were compiled into one workbook by the library's author (2021). Their compilation is described in Menegollo et al. 2024, Cancer Res 84:2911-2925, https://doi.org/10.1158/0008-5472.CAN-23-3172. |
| `from_myc_mouse/ortholog_table.rds` | R/03, then R/04, R/05, R/07, R/14 | Human-mouse orthologs (`ortholog_one2one`, `ortholog_one2many`) from Ensembl Compara via biomaRt, built in the author's myc_mouse project. The Ensembl release is not recorded. | "Ensembl imposes no restrictions on access to, or use of, the data provided and the software used to analyse and present it." (https://jun2026.archive.ensembl.org/info/about/legal/disclaimer.html) | derived table |
| `from_myc_mouse/gene_sets_list.rds` | R/05 (only its 17 `MYC_*` sets) | Built by the author in myc_mouse (`scripts/01_load_data.R`): 22 MitoCarta-derived, 50 MSigDB Hallmark and 17 MYC sets | The author's file. Its contents keep their sources' terms: MSigDB, CC BY 4.0; MitoCarta3.0 and the Felsher MYC signatures, see below. | - |
| `from_myc_mouse/cell_death_genes_consolidated.rds` | R/05 (`CDC_*`) | The author's cell-death catalogue, curated from GO, KEGG, Reactome and the MSigDB Hallmarks; orthology via MyGene.info and HomoloGene | The author's file. It carries KEGG membership flags; MSigDB says its KEGG sets are "under license to the Broad Institute, Inc., with qualified permission". | - |
| `user_curated/GS_metabolic_genes_list.xlsx` | R/04 | The group's metabolic gene compendium from its prior TCGA work. The `mouse orthologs` sheet was pre-mapped by the group. Its compilation is described in Menegollo et al. 2024, Cancer Res 84:2911-2925, https://doi.org/10.1158/0008-5472.CAN-23-3172. | The group's file | - |
| `user_curated/METABRIC_bicluster_gene_lists.csv` | R/04 | The group's METABRIC gene lists; see [below](#metabric-gene-lists) | The group's file | derived from the group's workbook |
| `README.md`, `SHA256SUMS`, `from_myc_mouse/README.md`, `mammary_dev_atlases/README.md` | - | documentation | - | - |

### The ChIP-Atlas pin

v1 uses the ChIP-Atlas tables as they were on 2026-06-18. ChIP-Atlas updates
its tables in place, so these files are shipped and pinned by `SHA256SUMS`
rather than downloaded, and R/07 never downloads a table that is present. On
2026-11-21 the served tables compared as follows:

- E2f1, Esr1 and Nrf1 were unchanged.
- Esrra, Gabpa and Myc had changed (Myc went from 196 to 200 columns). With the
  current Gabpa table, 4 of the 500 genes in `TFT_GABPA_CHIPATLAS` change.
- Ppargc1a is now served. It returned 404 in June, so v1 has no
  `TFT_PPARGC1A_CHIPATLAS`. `options(mgsl.chipatlas_download = TRUE)` lets R/07
  download tables that are absent, Ppargc1a included, which changes the library.

## Downloaded: MitoCarta3.0

| File | Read by | Source | Terms |
|---|---|---|---|
| `Mouse.MitoCarta3.0.xls` | R/02 (sheets 2 and 4) | MitoCarta3.0 mouse inventory, Broad Institute. Rath S et al. 2021, Nucleic Acids Res 49:D1541, https://doi.org/10.1093/nar/gkaa1011. Page: https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways | Not addressed: the page has no licence or terms, only a "Citation:" list. Not redistributed here. |

`data/fetch_inputs.R` downloads the file the MitoCarta3.0 page links to,
https://sites.broadinstitute.org/files/mitocarta/files/documents/mouse.mitocarta3.0.xls,
and keeps it only if its SHA-256 matches `SHA256SUMS`. Three byte-different
copies of the same workbook are known:

| Copy | Bytes | SHA-256 |
|---|---|---|
| Served by the page link on 2026-11-21; recorded in `SHA256SUMS` | 11,000,832 | `07a366b941d0a1e79edd96635bf8377ef83fb09e49a666bf0ced6e4f080fbe03` |
| The copy v1.0 was built from | 10,983,424 | `c9fe7ed747207ed6372be2ed51ed6fbf6cb3c8958959651bf8f6454ac7b9ea3e` |
| Served by the legacy URL `https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Mouse.MitoCarta3.0.xls` on 2026-11-21 | 10,983,424 | `283acf0abbe7206ef9184f697b3cc88a43021990eb5f970ac62f9ccbd034cf96` |

- **Sheet comparison (2026-11-21).** All four sheets (`Description`, `A Mouse
  MitoCarta3.0`, `B Mouse All Genes`, `C MitoPathways`) read identically with
  `readxl::read_xls()` in the three copies. The legacy copy differs from the
  v1.0 copy in 11 bytes of file metadata.
- **Rebuild.** A rebuild with the downloaded copy reproduced every file in
  `outputs/` byte for byte (see `README.md`).
- **The v1.0 copy.** `data/check_inputs.R` accepts it too.
- **If the server's file changes again,** the download is rejected. To judge a
  new copy, save it as `Mouse.MitoCarta3.0.xls`, run `R/02` (after `R/00`), and
  compare the sets in `results/mitocarta_sets.rds` with the `MITOCARTA_*`
  lines of `outputs/gmt/by_category/01_mitocarta_mouse.gmt`.

## Not distributed: place by hand

These files have no stable download URL, and their terms do not grant
redistribution:

- some have no licence;
- some are CC BY-NC-ND 4.0, which allows sharing only unmodified copies;
- some are not open access.

To rebuild, obtain each from its source, save it at the path given (relative to
`data/raw/`), and run `Rscript data/check_inputs.R`.

**Only the author's copies match the checksums.** Apart from the Henry files
(shipped above), the atlas workbooks were copied into new workbooks or re-saved
by the author in May-June 2026, so a file downloaded from a publisher will
differ in bytes, and for the new workbooks also in layout. The "Layout read"
column gives what the scripts expect. A file you assemble with that layout
will run, but its checksum will not match and the sets built from it may
differ from v1.

| File(s) | Read by | Source | Terms | Layout read |
|---|---|---|---|---|
| `mammary_dev_atlases/Gray-et-al_2023_Suppl1.xlsx` | R/06 | Gray GK et al. 2023, Cell Rep 42:113293, https://doi.org/10.1016/j.celrep.2023.113293 (PMC10840493). All five Gray workbooks were made from the article's supplementary files, not from its Mendeley Data deposits. Major lineage signatures, assembled by the author (June 2026). | CC BY-NC-ND 4.0 (the article) | sheet `Lineage_Signatures`: gene columns `AP`, `HS`, `BA` |
| `mammary_dev_atlases/Gray-et-al_2023_Suppl2.xlsx` | R/06 | Gray et al. 2023, as above. HE vs LE subtype DE per lineage; the study authors' workbook, re-saved by the author (June 2026) | as above | sheets `AP_hivslo_Diff_Express`, `HS_hivslo_Diff_Express`, `BA_hivslo_Diff_Express`; columns `Gene_Name`, `Score`, `log2FC`, `Fold_Change`, `pvals`, `pvals_adj` |
| `mammary_dev_atlases/Gray-et-al_2023_Suppl3.xlsx` | R/07 lane 2 | Gray et al. 2023, as above. CHEA3 upstream-regulator rankings, HE/LE; re-saved as Suppl2 | as above | sheets `APhi_CHEA`, `APlo_CHEA`, `HShi_CHEA`, `HSlo_CHEA`, `BAhi_CHEA`, `BAlo_CHEA`; columns `TF`, `Rank`, `Score`, `Overlapping_Genes` (comma-separated) |
| `mammary_dev_atlases/Gray-et-al_2023_Suppl4.xlsx` | R/06 | Gray et al. 2023, as above. TEB vs duct DE per lineage; re-saved as Suppl2 | as above | sheets `AP_TEBvsDuct`, `HS_TEBvsDuct`, `BA_TEBvsDuct`; columns as Suppl2 |
| `mammary_dev_atlases/Gray-et-al_2023_Suppl5.xlsx` | R/07 lane 2 | Gray et al. 2023, as above. CHEA3 rankings, TEB/duct; re-saved as Suppl2 | as above | sheets `AP_TEB_CHEA`, `AP_Duct_CHEA`, `HS_TEB_CHEA`, `HS_Duct_CHEA`, `BA_TEB_CHEA`, `BA_Duct_CHEA`; columns as Suppl3 |
| `mammary_dev_atlases/Giraddi-et-al_2018_Suppl3.xlsx` | R/06 | Giraddi RR et al. 2018, Cell Rep 24:1653, https://doi.org/10.1016/j.celrep.2018.07.025 (PMC6301014). Table S3 (NMF signatures) | CC BY-NC-ND 4.0: "This is an open access article under the CC BY-NC-ND license" | sheets `fMaSC`, `MMPr`, `Matrix`, `Immune`, `Basal`, `Luminal` (signature in the last column, its label in the first row); `Balancer signatures` (`Basal Balancer Sig`, `Luminal Balancer Sig`); `fMaSCsubclusters` (`5a genes`, `5bgenes`); `MMPrsubclusters` (`Group 6a`, `Group 6b`) |
| `mammary_dev_atlases/Chung-et-al_2019_Suppl2.xlsx` | R/07 lane 3 | Chung C-Y et al. 2019, Cell Rep 29:495, https://doi.org/10.1016/j.celrep.2019.08.089 (PMC6887110). Table S2 (chromVAR TF clusters) | CC BY-NC-ND 4.0, in the same words | first sheet: a title row, then a header row; columns 1-3 are TF, cluster, annotation |
| `mammary_dev_atlases/Chung-et-al_2019_Suppl3.xlsx` | R/06 | as above. Table S3 (cluster-specific open/closed genes) | as above | sheet `Cluster-specific signatures`: row 1 a title, row 2 set labels, genes below |
| `mammary_dev_atlases/Scheele-et-al_2017_Suppl1.xlsx` | R/06 | Scheele CLGJ et al. 2017, Nature 542:313, https://doi.org/10.1038/nature21046. Supplementary Table 1 (StemID clusters) | No licence found: the journal is subscription-only, and the PMC author manuscript (PMC6097610) has no reuse statement. | sheets `Cluster 1` to `Cluster 9`; five columns: gene, mean non-cluster, mean cluster, fold change, p-value |
| `mammary_dev_atlases/Garcia-Sola-et-al_2021_Suppl{1,2,3}.xlsx` | R/06 | Garcia Sola ME et al. 2021, J Mammary Gland Biol Neoplasia 26:29, https://doi.org/10.1007/s10911-021-09488-1. Supplementary Tables 1-3 | No licence: the Europe PMC record has `"isOpenAccess":"N"` and `"availability":"Subscription required"`. | sheets `CellType_Markers` (Suppl1), `HS_Markers` (Suppl2), `Alveolar_Markers` (Suppl3); Seurat FindAllMarkers columns `gene`, `avg_logFC`, `p_val_adj`, `cluster` |
| `from_myc_mouse/cell-death/<modality>.csv` (15 files) | R/05 (`TANG_*`), then R/10 | RCDdb, http://chenyclab.com/RCDdb. Wang et al. 2024, Comput Struct Biotechnol J 23:3211-3221, https://doi.org/10.1016/j.csbj.2024.08.012. One export per regulated cell-death type. The project credited these lists to "Tang et al. 2024" with this DOI; its authors are Wang et al. The `TANG_*` set names are unchanged. | The website states: "The RCDdb database is freely available to the research community using the web link (http://chenyclab.com/RCDdb). Users are not required to register or login to access features in the database." It states no licence, and PubMed shows only "© 2024 The Authors." for the article. Not redistributed here. | columns `deathtype`, `gene` (human symbols), `description`, `gene_id`, `gene_biotype`, `pmid`, `comment`; R/05 reads `gene` |
| `from_myc_mouse/myc_signature_genesets.gmx` | R/05, an optional cross-check (skipped when absent; no output depends on it) | Felsher MYC signature compendium (human GMX: MSigDB MYC sets plus Felsher-lab sets), from Sullivan DK et al. 2022, Oncogene 41:4960-4970, https://doi.org/10.1038/s41388-022-02458-9. Its `MYC_UP.V1_UP` set (`MYC_MYC_UP.V1_UP` in the library) is from the MSigDB oncogenic signatures: Bild et al. 2006, Nature 439:353-357, https://doi.org/10.1038/nature04296 | Not open access: "© 2022. The Author(s), under exclusive licence to Springer Nature Limited." (PubMed) | GMX: one set per column, name and description in rows 1-2 |
| `from_myc_mouse/felsher_integrative_signature.csv` | not read | Felsher integrative MYC signature: the 67-gene signature of Supplementary Table 8 of Sullivan et al. 2022 (above) | as above | - |
| `from_myc_mouse/mitocarta_pathways.csv` | not read | A legacy custom subset of the MitoCarta3.0 MitoPathways, from myc_mouse | MitoCarta3.0's | - |

Checksums (SHA-256 of the files v1 was built from; also in `SHA256SUMS`):

| File | SHA-256 |
|---|---|
| `mammary_dev_atlases/Gray-et-al_2023_Suppl1.xlsx` | `01874e99a17cf948f2a294a5aeffab18b13d8b83b5eefe91def56f0cde9da72c` |
| `mammary_dev_atlases/Gray-et-al_2023_Suppl2.xlsx` | `024d9aaee2d83cefbad72a66fbcb5d32ebd2469bfb1ef111528788c60e8e6311` |
| `mammary_dev_atlases/Gray-et-al_2023_Suppl3.xlsx` | `750deef9e0e1dad50e2a3f34648dbb0a61121f85daf59d951608ca829175c5b2` |
| `mammary_dev_atlases/Gray-et-al_2023_Suppl4.xlsx` | `b9121a09a29001e958eaf8c04cde1cd04f8179e79822a3fd5b0a1c5861cedd69` |
| `mammary_dev_atlases/Gray-et-al_2023_Suppl5.xlsx` | `c3960db73de64f6caf7116d646d0777a4ed93069d314eb4d3263ab7e07b72a2d` |
| `mammary_dev_atlases/Giraddi-et-al_2018_Suppl3.xlsx` | `c662184afcec5ec7ee65a9809f464ea657a9313a99798a8e403d4d18a3e8e703` |
| `mammary_dev_atlases/Chung-et-al_2019_Suppl2.xlsx` | `da2fd7a33444a454011d7eb22a2004e43be09614caf602b645673612cbebdf86` |
| `mammary_dev_atlases/Chung-et-al_2019_Suppl3.xlsx` | `b2fdf887e00420972067b8f2a6fc4e8b77dab86c11c836c673d6146b5627c925` |
| `mammary_dev_atlases/Scheele-et-al_2017_Suppl1.xlsx` | `0b3a112bd54510de362b7b5ea4b91717d7f03da99993beb3b3a0ea63dce564a3` |
| `mammary_dev_atlases/Garcia-Sola-et-al_2021_Suppl1.xlsx` | `844d04760786b1ac191ba94b6484af77728a88d4392eaeb768aa7d6e60907c8c` |
| `mammary_dev_atlases/Garcia-Sola-et-al_2021_Suppl2.xlsx` | `a033ea13c107208cdaee61d79575490442777d5a23920d7c524500de45b29090` |
| `mammary_dev_atlases/Garcia-Sola-et-al_2021_Suppl3.xlsx` | `333dfec10451d709795038992a9bd7852ea20a431747835ce87e5f60fad0da61` |
| `from_myc_mouse/cell-death/Alkaliptosis.csv` | `706d00e9bb58fb1d5a08f7b0bc03e5721159910883de16a56e25dda3d9a2e951` |
| `from_myc_mouse/cell-death/Apoptosis.csv` | `ed122e1629fd3800e3534e72b99ef56790ad066a0e63dbc4cd546b1a27d510df` |
| `from_myc_mouse/cell-death/Autophagy_dependent_cell_death.csv` | `2a69ad3365dd30865a894b0bbd78b983281afa08a2af9445f71dfd84f5cb78d3` |
| `from_myc_mouse/cell-death/Cuproptosis.csv` | `b0c6d0454ce19b8d3deb3162170ed1a3f49bd5e74d5c48a184ce895b21008afc` |
| `from_myc_mouse/cell-death/Disulfidptosis.csv` | `bc22b14bdb4a911f53699e181c27dfd96b0f0831506208a1014ef8b7c60268cf` |
| `from_myc_mouse/cell-death/Entotic_cell_death.csv` | `f62bb25915168b19e079e3108be2e22218eddabac4de32043a63ec4a8c3e75c3` |
| `from_myc_mouse/cell-death/Ferroptosis.csv` | `caccc71864a737dc0c085d856900eaff0c0fed7241c638c6ebff1201fe458770` |
| `from_myc_mouse/cell-death/Immunogenic_cell_death.csv` | `113edc07a94b53cbf69a2999f2745899e76f1940ead9646dc7de25a60a941a8d` |
| `from_myc_mouse/cell-death/Lysosome_dependent_cell_death.csv` | `70566450a71be5e2a8601a0fc7a2e5fafed96ad80ff1de1f5fb30bcd18a169ff` |
| `from_myc_mouse/cell-death/MPT_driven_necrosis.csv` | `712af88bcb4016a8d851b32d69e08804a3ad15951c090a245fc64bb0d9bd577b` |
| `from_myc_mouse/cell-death/NETotic_cell_death.csv` | `852a10bcdee6aa69d82832a8d68c6ccd16e39c9bb7c34c02428fbabfcba5ae25` |
| `from_myc_mouse/cell-death/Necroptosis.csv` | `fee32eea204edccccc7f5b69867053e42684e885d6feb08d49e6f28458babf35` |
| `from_myc_mouse/cell-death/Oxeiptosis.csv` | `e76c913b2c23f012d7dc0aefc99ea680631152ce02eb9c2b32d85d71a5f1c0c4` |
| `from_myc_mouse/cell-death/Parthanatos.csv` | `6feb7de916715f1854dee1c6a08db0521a785f8e50f40538e0733e35a906f00e` |
| `from_myc_mouse/cell-death/Pyroptosis.csv` | `c961f71b0e268b435106f24a1201853d6242559ab07a0ac6192a01510d1cefc0` |
| `from_myc_mouse/myc_signature_genesets.gmx` | `2eee59bd89ea683536dfa989aa46eb9150ac2b8f9456a74887e0ccd12f5dbcf5` |
| `from_myc_mouse/felsher_integrative_signature.csv` | `ef399ed0cae82f08cc85ffc3a5f2df38edfd2909dc5204d87e9347bb8c822e56` |
| `from_myc_mouse/mitocarta_pathways.csv` | `665eb0070ce6ec1d2239a85bf15f6b993c6a2b463f7c881e8a17c491c1bfd8c0` |

**With MitoCarta3.0 downloaded but without these files**, the build stops
partway; `source_all.R` stops at R/05.

- R/01 to R/04, R/09 and R/11 run.
- R/05 stops at the missing RCDdb lists.
- R/06 and R/07 stop at the first missing workbook.
- R/08, R/10 and R/12 to R/14 then lack the earlier scripts' results.

## METABRIC gene lists

`user_curated/METABRIC_bicluster_gene_lists.csv` holds the 18 gene lists R/04
reads: columns `list` and `gene` (human symbols), 8,934 rows.

- **What they are.** They come from the group's bicluster, high-CV and
  metabolic-gene analysis of METABRIC (Curtis C et al. 2012, Nature 486:346,
  https://doi.org/10.1038/nature10983): group 1 and group 2 lists for each of
  the subtypes MB1-MB3.
- **How the CSV was made.** It was written on 2026-11-21 from the first
  (`Gene`) column of the sheets `MB<N>.<bicluster|hi.cv|metab>.group<G>` of the
  group's workbook `METABRIC_allSampleParameters_allBiclustergenelists_corrected_groups2.xlsx`
  (SHA-256 `b2df11b0b293a5bc8dd5232fdf5473710a29e96b8fcb6a103907bd010d79038b`).
  It keeps the workbook's sheet order and gene order. The sheets had no empty
  or duplicate symbols.
- **Check.** Reading the CSV gives the same 18 gene vectors as reading the
  sheets did, and the rebuild reproduced the `METABRIC_*` sets byte for byte.
- **What is left out.** The workbook is not distributed. Its `allSampleParameters`
  sheet holds per-patient clinical data (1,981 samples, 101 columns). Its other
  content is not read by the build and is not carried over: the per-gene `cv`
  column of the 18 list sheets, and the `MB<N>.hi.cv.genes.cv`,
  `MB<N>.bicluster.genes.cv`, `MB<N>.allgenome.cv` and
  `MB<N>.all.metab.genes.cv` sheets.

## Inputs from R packages

- **MSigDB 2026.1**, used by R/01 through **msigdbr 26.1.0**.
  - On first use the package downloads `msigdb.2026.1.zip` from Zenodo record
    18968178, checks its md5 (`512ba99c6827141a9d471972b812d4ac`) and caches it.
  - Terms: CC BY 4.0, with exceptions. KEGG legacy and BioCarta sets come
    "under license to the Broad Institute, Inc. with qualified permission to
    include in this release"; KEGG MEDICUS sets are CC BY-SA 4.0
    (https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp).
  - v1 contains 23 KEGG legacy sets, 1 BioCarta set and no KEGG MEDICUS sets.
- **DoRothEA mouse regulons** (`dorothea_mm`, dorothea 1.23.0), used by R/07.
  - "DoRothEA is intended only for academic use as in contains resources
    whose licenses don't permit commercial use." (https://saezlab.github.io/dorothea/)
  - v1 contains 76 sets built from it (`TFT_*_DOROTHEA_ABC`, `TFT_*_CHUNG`),
    and the Category 7 and 9 sets built on those.
