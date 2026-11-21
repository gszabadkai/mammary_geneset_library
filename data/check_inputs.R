# data/check_inputs.R
# =============================================================================
# Check the build inputs in data/raw/ against data/raw/SHA256SUMS.
#
# Not every input is distributed with this repository (see data/raw/README.md):
#   - MitoCarta3.0 is downloaded by data/fetch_inputs.R;
#   - twelve atlas supplements, the 15 RCDdb cell-death lists and three files
#     the build does not need are placed by hand.
# For every file listed in SHA256SUMS this script reports whether it is present
# and whether its SHA-256 matches, and which build script reads it.
#
#   Rscript data/check_inputs.R        (from anywhere in the repository)
#
# Exit status under Rscript: 0 when every input the build reads is present and
# verified, 1 otherwise. Base R only; tools::sha256sum() needs R >= 4.5.0.
# =============================================================================

local({
  if (!exists("sha256sum", envir = asNamespace("tools"), inherits = FALSE)) {
    stop("tools::sha256sum() needs R >= 4.5.0. Alternatively run ",
         "`shasum -a 256 -c SHA256SUMS` in data/raw/ (missing files are ",
         "reported as failures).")
  }

  # --- locate the repository root ------------------------------------------
  find_root <- function() {
    cands <- character(0)
    if (requireNamespace("here", quietly = TRUE)) cands <- c(cands, here::here())
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    if (length(f) == 1L) cands <- c(cands, dirname(dirname(normalizePath(f))))
    cands <- c(cands, getwd(), dirname(getwd()))
    for (d in cands) {
      if (file.exists(file.path(d, "data", "raw", "SHA256SUMS"))) {
        return(normalizePath(d))
      }
    }
    stop("Cannot find data/raw/SHA256SUMS. Run this script from the ",
         "repository root.")
  }
  raw_dir <- file.path(find_root(), "data", "raw")

  # --- read SHA256SUMS ("<sha256>  <path relative to data/raw>") -----------
  lines <- readLines(file.path(raw_dir, "SHA256SUMS"), warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  m <- regmatches(lines, regexec("^([0-9a-f]{64}) [ *](.+)$", lines))
  if (any(lengths(m) != 3L)) {
    stop("Unreadable line(s) in SHA256SUMS: ",
         paste(lines[lengths(m) != 3L], collapse = " | "))
  }
  sums <- data.frame(
    path     = vapply(m, `[`, character(1), 3L),
    expected = vapply(m, `[`, character(1), 2L),
    stringsAsFactors = FALSE
  )

  # --- how each input is obtained, and which script reads it ---------------
  # MitoCarta: the v1.0 build used a copy with this checksum. Its four sheets
  # are identical to the file data/fetch_inputs.R downloads, so it is accepted
  # too (data/raw/README.md records the comparison).
  v1_copies <- c(
    "Mouse.MitoCarta3.0.xls" =
      "c9fe7ed747207ed6372be2ed51ed6fbf6cb3c8958959651bf8f6454ac7b9ea3e"
  )
  by_hand <- function(p) {
    grepl("^mammary_dev_atlases/(Scheele|Garcia-Sola|Giraddi|Chung|Gray)-", p) |
      startsWith(p, "from_myc_mouse/cell-death/") |
      p %in% c("from_myc_mouse/myc_signature_genesets.gmx",
               "from_myc_mouse/felsher_integrative_signature.csv",
               "from_myc_mouse/mitocarta_pathways.csv")
  }
  used_by <- function(p) {
    if (p == "Mouse.MitoCarta3.0.xls") return("R/02")
    if (startsWith(p, "chipatlas/")) return("R/07")
    if (p == "from_myc_mouse/ortholog_table.rds") return("R/03")
    if (p == "from_myc_mouse/myc_signature_genesets.gmx") {
      return("R/05, optional cross-check")
    }
    if (p %in% c("from_myc_mouse/felsher_integrative_signature.csv",
                 "from_myc_mouse/mitocarta_pathways.csv",
                 "mammary_dev_atlases/Saeki-et-al_2021_Suppl5.xlsx")) {
      return("not read")
    }
    if (startsWith(p, "from_myc_mouse/")) return("R/05")
    if (p %in% c("mammary_dev_atlases/Gray-et-al_2023_Suppl3.xlsx",
                 "mammary_dev_atlases/Gray-et-al_2023_Suppl5.xlsx",
                 "mammary_dev_atlases/Chung-et-al_2019_Suppl2.xlsx")) {
      return("R/07")
    }
    if (startsWith(p, "mammary_dev_atlases/")) return("R/06")
    if (startsWith(p, "user_curated/")) return("R/04")
    "?"
  }
  sums$obtain  <- ifelse(sums$path == "Mouse.MitoCarta3.0.xls", "fetch",
                         ifelse(by_hand(sums$path), "by hand", "shipped"))
  sums$used_by <- vapply(sums$path, used_by, character(1), USE.NAMES = FALSE)
  sums$needed  <- !grepl("optional|not read", sums$used_by)

  # --- check ----------------------------------------------------------------
  full    <- file.path(raw_dir, sums$path)
  present <- file.exists(full)
  actual  <- rep(NA_character_, nrow(sums))
  actual[present] <- unname(tools::sha256sum(full[present]))
  alt <- unname(v1_copies[sums$path])
  sums$status <- ifelse(!present, "MISSING",
                 ifelse(actual == sums$expected, "OK",
                 ifelse(!is.na(alt) & actual == alt, "OK (v1.0 copy)",
                        "MISMATCH")))

  used_txt <- ifelse(sums$used_by == "not read", "not read by the build",
                     sums$used_by)
  row_fmt <- "%-15s %-8s %-27s %s\n"
  cat("Inputs in ", raw_dir, " (checked against SHA256SUMS)\n\n", sep = "")
  cat(sprintf(row_fmt, "status", "obtain", "read by", "file"), sep = "")
  cat(sprintf(row_fmt, sums$status, sums$obtain, used_txt, sums$path),
      sep = "")

  ok    <- startsWith(sums$status, "OK")
  short <- sums$needed & !ok
  cat("\n", sum(ok), " of ", nrow(sums), " files verified. ", sep = "")
  if (any(sums$status == "MISMATCH")) {
    cat("\nChecksum mismatch (the file differs from the one v1 was built ",
        "from):\n", paste0("  ", sums$path[sums$status == "MISMATCH"],
                           collapse = "\n"), "\n", sep = "")
  }
  if (!any(short)) {
    cat("Every input the build reads is present and verified.\n",
        "Build with: LC_ALL=en_US.UTF-8 Rscript -e 'source(\"source_all.R\")'\n",
        sep = "")
  } else {
    cat(sum(short), " input(s) the build reads are missing or differ.\n",
        sep = "")
    if (any(short & sums$obtain == "fetch")) {
      cat("  - Run `Rscript data/fetch_inputs.R` for MitoCarta3.0.\n")
    }
    if (any(short & sums$obtain == "by hand")) {
      cat("  - ", sum(short & sums$obtain == "by hand"),
          " file(s) must be placed by hand; data/raw/README.md says where ",
          "to obtain each.\n", sep = "")
    }
    if (any(short & sums$obtain == "shipped")) {
      cat("  - ", sum(short & sums$obtain == "shipped"),
          " file(s) distributed with the repository are missing or changed; ",
          "restore them from git.\n", sep = "")
    }
    cat("The released GMTs in outputs/gmt/ do not depend on these inputs.\n")
    if (!interactive()) quit(save = "no", status = 1L)
  }
  invisible(sums)
})
