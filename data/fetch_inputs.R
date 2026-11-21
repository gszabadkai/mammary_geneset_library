# data/fetch_inputs.R
# =============================================================================
# Download the build inputs that have a stable public URL but may not be
# redistributed, and verify each against data/raw/SHA256SUMS.
#
#   Rscript data/fetch_inputs.R        (from anywhere in the repository)
#
# One file at present: the MitoCarta3.0 mouse inventory, from the link on the
# MitoCarta3.0 page. A download is kept only if its SHA-256 matches
# SHA256SUMS; a file that already matches is left alone. v1.0 was built from a
# copy with a different checksum but identical sheets (see data/raw/README.md).
#
# The other inputs that are not distributed have no download URL. Place them by
# hand (data/raw/README.md), then run `Rscript data/check_inputs.R`.
#
# Exit status under Rscript: 0 when every file is present and verified, 1
# otherwise. Base R only; tools::sha256sum() needs R >= 4.5.0.
# =============================================================================

local({
  if (!exists("sha256sum", envir = asNamespace("tools"), inherits = FALSE)) {
    stop("tools::sha256sum() needs R >= 4.5.0.")
  }

  # --- locate the repository root (same rule as data/check_inputs.R) --------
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

  lines <- readLines(file.path(raw_dir, "SHA256SUMS"), warn = FALSE)
  m <- regmatches(lines, regexec("^([0-9a-f]{64}) [ *](.+)$", lines))
  m <- m[lengths(m) == 3L]
  expected_sha <- stats::setNames(vapply(m, `[`, character(1), 2L),
                                  vapply(m, `[`, character(1), 3L))

  # --- what to fetch ----------------------------------------------------------
  # Source page (citation and terms):
  # https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways
  fetch <- data.frame(
    path = "Mouse.MitoCarta3.0.xls",
    url  = paste0("https://sites.broadinstitute.org/files/mitocarta/files/",
                  "documents/mouse.mitocarta3.0.xls"),
    stringsAsFactors = FALSE
  )

  old_timeout <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(old_timeout), add = TRUE)

  failed <- character(0)
  for (i in seq_len(nrow(fetch))) {
    p    <- fetch$path[i]
    url  <- fetch$url[i]
    dest <- file.path(raw_dir, p)
    want <- unname(expected_sha[p])
    if (is.na(want)) stop("No SHA256SUMS entry for ", p)

    if (file.exists(dest) && identical(unname(tools::sha256sum(dest)), want)) {
      message(p, ": already present, checksum OK")
      next
    }

    part <- paste0(dest, ".part")
    ok <- tryCatch({
      utils::download.file(url, part, mode = "wb", quiet = TRUE)
      TRUE
    }, error = function(e) {
      message(p, ": download failed from ", url, "\n  ", conditionMessage(e))
      FALSE
    })
    if (!ok) {
      unlink(part)
      failed <- c(failed, p)
      next
    }

    got <- unname(tools::sha256sum(part))
    if (!identical(got, want)) {
      unlink(part)
      message(p, ": checksum mismatch, download not kept\n",
              "  expected ", want, "\n",
              "  received ", got, "\n",
              "  The server's copy has changed since 2026-11-21. ",
              "data/raw/README.md describes how to check that its sheets ",
              "still match.")
      failed <- c(failed, p)
      next
    }

    replaced <- file.exists(dest)
    if (replaced) unlink(dest)
    if (!file.rename(part, dest)) {
      unlink(part)
      message(p, ": could not move the download into place")
      failed <- c(failed, p)
      next
    }
    message(p, ": downloaded, checksum OK",
            if (replaced) " (replaced a file with a different checksum)" else "")
  }

  if (length(failed) > 0) {
    message("Not fetched: ", paste(failed, collapse = ", "))
    if (!interactive()) quit(save = "no", status = 1L)
  } else {
    message("Done. Check all inputs with `Rscript data/check_inputs.R`.")
  }
  invisible(failed)
})
