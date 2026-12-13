# rel089 flat fix: the same trace as probe-tests.R (cert_build() at its
# exit) on corpus draws: per fit, the flat result, the records, the
# fit-time SE analysis. Reads dev/fitcorpus/ of this tree.
#   Rscript dev/rel089-flatfix/probe-corpus.R <ids,comma> <draws> <out.tsv> [lib]
a <- commandArgs(TRUE)
lib <- if (length(a) >= 4) a[4] else "C:/Users/adf44/source/r/rellib-r30"
.libPaths(c(strsplit(lib, ";", fixed = TRUE)[[1L]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
`%||%` <- function(a, b) if (is.null(a)) b else a
source("dev/fitcorpus/lib.R")
rows <- new.env()
rows$r <- list()
one <- function(fit, flat, recs) {
  an <- if (is.environment(fit$cache)) fit$cache$se_fit_an
  lost <- an$lost
  rr <- vapply(recs, function(r) paste0(r$reason, "[",
                                        paste(r$pars, collapse = "+"), "]"), "")
  data.frame(run = isTRUE(flat$run), ratio = if (is.null(flat)) NA else flat$ratio,
             flat = isTRUE(flat$flat), source = flat$source %||% NA,
             fpars = paste(flat$pars, collapse = "+"),
             recs = paste(rr, collapse = " "),
             tier = if (is.null(an$tier)) NA else an$tier,
             lost = paste(paste0(names(lost), ":", lost), collapse = "+"),
             stringsAsFactors = FALSE)
}
trace("cert_build", where = ns, print = FALSE, exit = quote({
  r <- tryCatch(get("one", globalenv())(fit, flat, recs),
                error = function(e) data.frame(run = NA, recs = paste("ERR",
                  conditionMessage(e))))
  assign("r", c(get("r", get("rows", globalenv())), list(r)),
         envir = get("rows", globalenv()))
}))
out <- list()
for (id in strsplit(a[1], ",", fixed = TRUE)[[1L]]) {
  cs <- fc_load_cases(id)[[1]]
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  for (k in seq_len(as.integer(a[2])) - 1L) {
    rows$r <- list()
    cap <- fc_capture(cs$fit(fc_draw_data(cs, k)))
    f <- cap$value
    r <- if (length(rows$r)) rows$r[[length(rows$r)]] else data.frame(run = NA)
    r$id <- id
    r$k <- k
    r$level <- if (inherits(f, "frmtmb_fit")) f$cert$level else "error"
    r$wcls <- paste(cap$wcls, collapse = ";")
    r$mcls <- paste(cap$mcls, collapse = ";")
    se <- tryCatch(fc_pkg_se(f), error = function(e) NULL)
    r$se_nan <- if (is.null(se)) NA else paste(names(se)[!is.finite(se)], collapse = "+")
    out[[length(out) + 1L]] <- r
    cat(id, k, r$level, "flat", r$flat, signif(r$ratio, 3), r$fpars, "|", r$recs,
        "| tier", r$tier, "| lost", r$lost, "| SE not finite:", r$se_nan, "\n")
  }
}
cols <- unique(unlist(lapply(out, names)))
df <- do.call(rbind, lapply(out, function(x) {
  for (n in setdiff(cols, names(x))) x[[n]] <- NA
  x[cols]
}))
utils::write.table(df, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat("PROBE CORPUS DONE\n")
