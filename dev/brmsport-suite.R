# The brms release whose tests and source the ported suite reads, and
# the library stack it runs against. Every script of the port sources
# this file, so a later brms release is a new default for
# brms_suite_dir and a new row of brms_suite_sha256, and nothing else.
#
# FRMTMB_BRMS_SUITE names the extracted brms package, relative to the
# frmtmb tree or absolute. The version is read from its DESCRIPTION, so
# a "# GENERATED ... from brms <version>" header cannot name a release
# the generator did not read.
brms_suite_dir <- Sys.getenv("FRMTMB_BRMS_SUITE",
                             "dev/brms-suite/brms-2.24.0/brms")
brms_suite_tests <- file.path(brms_suite_dir, "tests", "testthat")
brms_suite_version <- local({
  d <- file.path(brms_suite_dir, "DESCRIPTION")
  if (file.exists(d)) unname(read.dcf(d, fields = "Version")[1L, 1L]) else NA
})

# The sha256 of each CRAN tarball, as dev/brms-suite-audit.md section 1
# records it. The extracted tree is trusted only because it came from
# its tarball, so a release with no row here is refused.
brms_suite_sha256 <- c(
  "2.23.0" = paste0("b5f5bb5604ec3f87b3ad99f0da4e6a37",
                    "d8c5488221e8abe459171340992c37a5"),
  "2.24.0" = paste0("b8271615ec73df26c862d6d705135bd6",
                    "ce0de1cf323e1a48cee3c6808fddce0a"))

brms_suite_check <- function() {
  if (!dir.exists(brms_suite_tests)) {
    stop("no brms suite at ", brms_suite_tests, ": set FRMTMB_BRMS_SUITE")
  }
  v <- brms_suite_version
  if (is.na(v) || !v %in% names(brms_suite_sha256)) {
    stop("brms ", v, " has no sha256 in dev/brmsport-suite.R")
  }
  tb <- file.path("dev/brms-suite", sprintf("brms_%s.tar.gz", v))
  h <- digest::digest(file = tb, algo = "sha256")
  if (!identical(h, unname(brms_suite_sha256[v]))) {
    stop("brms tarball sha256 mismatch: ", tb, " ", h)
  }
  invisible(v)
}

# The assertion count of a bin, from dev/brmssuite-classified.tsv, which
# dev/brmssuite-classify.R writes from the same tree. A count typed into
# a stopifnot() was right for one release only.
brms_suite_n <- function(bins, file = NULL) {
  cls <- utils::read.delim("dev/brmssuite-classified.tsv",
                           stringsAsFactors = FALSE)
  keep <- cls$bin %in% bins & (is.null(file) | cls$file %in% file)
  sum(cls$expects[keep])
}

# FRMTMB_PORT_LIB is one library or several separated by ";" (a release
# library, then an upstream one with a newer brms), ahead of the user
# library, as dev/release/run-tests.R reads FRMTMB_RELLIB.
brms_suite_libs <- function() {
  lib <- Sys.getenv("FRMTMB_PORT_LIB", "C:/Users/adf44/source/r/rellib-r26")
  lib <- strsplit(lib, ";", fixed = TRUE)[[1L]]
  lib[nzchar(lib)]
}
brms_suite_set_libs <- function() {
  lib <- brms_suite_libs()
  .libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
  invisible(lib)
}

# Printed at the top of every log, so a log says which brms and which
# frmtmb it measured without a reader trusting the environment.
brms_suite_header <- function() {
  pv <- function(p) {
    d <- find.package(p, quiet = TRUE)
    if (!length(d)) return(sprintf("%s absent", p))
    sprintf("%s %s %s", p, format(utils::packageVersion(p, dirname(d))),
            dirname(d))
  }
  cat("libPaths:", .libPaths(), "\n")
  cat("pkg:", pv("brms"), "\n")
  cat("pkg:", pv("frmtmb"), "\n")
  cat("brms suite:", brms_suite_version, brms_suite_dir, "\n")
  d <- find.package("brms", quiet = TRUE)
  if (length(d) && !identical(format(utils::packageVersion(
    "brms", dirname(d))), brms_suite_version)) {
    cat("NOTE: the installed brms is not the suite's release\n")
  }
}
