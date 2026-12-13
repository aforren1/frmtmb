# rel089 flat fix: what the flat test sees on the fits of one core test
# file. cert_build() is traced at its exit: per fit, the flat result, the
# certificate records (reason and pars), the fit-time SE analysis (tier,
# lost parameters, deferred or not, the parameters other verdicts
# explained), and the model. The test file runs as the suite runs it
# (testthat, silent reporter); failures are counted.
#   Rscript dev/rel089-flatfix/probe-tests.R <test file> <out.tsv> [lib]
a <- commandArgs(TRUE)
lib <- if (length(a) >= 3) a[3] else "C:/Users/adf44/source/r/rellib-r30"
.libPaths(c(strsplit(lib, ";", fixed = TRUE)[[1L]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
library(testthat)
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
rows <- new.env()
rows$r <- list()
one <- function(fit, flat, recs) {
  an <- if (is.environment(fit$cache)) fit$cache$se_fit_an
  lost <- an$lost
  ex <- tryCatch(ns$se_explained_pars(fit)$pars, error = function(e) NA)
  rr <- vapply(recs, function(r) paste0(r$reason, "[",
                                        paste(r$pars, collapse = "+"), "]"), "")
  data.frame(
    model = substr(gsub("\\s+", " ", tryCatch(ns$model_label(fit),
                                              error = function(e) "?")), 1, 90),
    np = length(fit$opt$par), nre = length(fit$obj$env$random),
    run = isTRUE(flat$run), ratio = if (is.null(flat)) NA else flat$ratio,
    coords = flat$coords %||% NA,
    evals = attr(flat, "evals") %||% NA,
    flat = isTRUE(flat$flat), source = flat$source %||% NA,
    fpars = paste(flat$pars, collapse = "+"),
    recs = paste(rr, collapse = " "),
    tier = if (is.null(an$tier)) NA else an$tier,
    deferred = !is.null(fit$cache$se_deferred),
    explained_conv = format(fit$cache$se_explained %||% ""),
    lost = paste(paste0(names(lost), ":", lost), collapse = "+"),
    sexpl = paste(ex, collapse = "+"),
    stringsAsFactors = FALSE)
}
`%||%` <- function(a, b) if (is.null(a)) b else a
trace("cert_build", where = ns, print = FALSE, exit = quote({
  r <- tryCatch(get("one", globalenv())(fit, flat, recs),
                error = function(e) data.frame(model = paste("ERR",
                  conditionMessage(e))))
  assign("r", c(get("r", get("rows", globalenv())), list(r)),
         envir = get("rows", globalenv()))
}))
f <- a[1]
if (!file.exists(f)) f <- file.path("tests/testthat", f)
res <- testthat::test_file(f, package = "frmtmb",
                           env = testthat::test_env("frmtmb"),
                           reporter = "silent")
d <- as.data.frame(res)
cat("file", basename(f), "tests", nrow(d), "pass", sum(d$passed), "fail",
    sum(d$failed), "error", sum(d$error), "warning", sum(d$warning), "\n")
bad <- d[d$failed > 0 | d$error | d$warning > 0, c("test", "failed", "error", "warning")]
if (nrow(bad)) print(bad, row.names = FALSE)
all <- do.call(rbind, lapply(rows$r, function(x) {
  for (n in setdiff(c("model", "np", "nre", "run", "ratio", "coords", "evals", "flat", "source",
                      "fpars", "recs", "tier", "deferred", "explained_conv",
                      "lost", "sexpl"), names(x))) x[[n]] <- NA
  x
}))
all$file <- basename(f)
utils::write.table(all, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat("fits", nrow(all), "flat", sum(all$flat %in% TRUE), "\n")
cat("PROBE DONE\n")
