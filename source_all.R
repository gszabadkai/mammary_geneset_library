# source_all.R
# =============================================================================
# Convenience re-sourcing of the pipeline (scripts 00-12) in Positron.
#
# Run line by line with Cmd/Ctrl+Enter, OR source the whole file. Each numbered
# script already sources 00_setup_packages.R internally, so line 1 is optional
# but harmless. Order matters: 02 (MitoCarta) and 10 (apoptosis) must be re-run
# before 12 (assembly) so the OXPHOS dedup + MITO_NU prune propagate.
#
# NOTE: 01_pull_msigdb.R may hit the network and is slow; skip it if
# results/msigdb_sets.rds is already present and current.
# =============================================================================

source(here::here("R", "00_setup_packages.R"))            # packages (setup only)
source(here::here("R", "01_pull_msigdb.R"))               # MSigDB pull (slow/network)
source(here::here("R", "02_load_mitocarta.R"))            # FIX: OXPHOS dedup -> 157 sets
source(here::here("R", "03_ortholog_utilities.R"))        # ortholog mapping functions
source(here::here("R", "04_load_user_curated_sets.R"))    # FIX: GS_METAB MGI casing / METABRIC / Pommier
source(here::here("R", "05_load_myc_mouse_assets.R"))     # MYC_* / Tang / CDC
source(here::here("R", "06_build_mammary_dev_sets.R"))    # MG_* + MG_SIG_* (179)
source(here::here("R", "07_build_tf_target_sets.R"))      # TFT_* (444)
source(here::here("R", "08_build_intersection_sets.R"))   # Category 7 (16)
source(here::here("R", "09_build_metabolism_sets.R"))     # METAB_* (39)
source(here::here("R", "10_build_apoptosis_sets.R"))      # FIX: MITO_NU prune -> 41 sets
source(here::here("R", "11_build_proliferation_controls.R")) # PROLIF_* (14)
source(here::here("R", "12_qc_filter_and_dedup.R"))       # assembly -> library (~986)
source(here::here("R", "13_finalize_library.R"))          # passthrough -> final_library_* (NO merge)
source(here::here("R", "14_export_gmts.R"))               # master + 9 category + human GMTs

# Minimal re-source for the GS_METAB casing fix (02 + 10 already re-sourced):
# source(here::here("R", "04_load_user_curated_sets.R"))
# source(here::here("R", "12_qc_filter_and_dedup.R"))
# source(here::here("R", "13_finalize_library.R"))
# source(here::here("R", "14_export_gmts.R"))
