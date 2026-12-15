# Reviewer of lane certlow: one test file, one R process, with a tracer
# that records every fit's certificate (frm() exit) and, for each fit with
# an SE-check "flat" loss, what the flat test would read on its own.
# Usage: Rscript dev/certlow-rev-run.R <rev|base> <pkg> <test file> <out tsv>
local({
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]; p <- a[2]; f <- a[3]; out <- a[4]
LIB <- "C:/Users/adf44/source/r/rellib-r31"
.libPaths(c(if (arm == "rev") "C:/Users/adf44/source/r/wt-certlow-rev-lib",
            LIB, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
mk <- "C:/Users/adf44/Documents/.R/Makevars.win"
if (file.exists(mk)) Sys.setenv(R_MAKEVARS_USER = mk)
Sys.setenv(NOT_CRAN = "true", FRMTMB_BRMS_FIT_TESTS = "true")
suppressMessages(library(testthat))
suppressMessages(library(p, character.only = TRUE))
cat("HEAD arm", arm, "frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "RTMB", format(packageVersion("RTMB")),
    "brms", format(packageVersion("brms")), "\n")
out <- normalizePath(out, winslash = "/", mustWork = FALSE)
unlink(out)
Sys.setenv(CLREV_OUT = out)
ns <- asNamespace("frmtmb")
tr <- new.env()
tr$busy <- FALSE
assign(".clrev", tr, envir = globalenv())
desc_now <- function() {
  cs <- sys.calls()
  d <- NA_character_
  for (cl in cs) {
    fn <- tryCatch(deparse(cl[[1L]])[1L], error = function(e) "")
    if (fn %in% c("test_that", "testthat::test_that")) {
      d <- tryCatch(as.character(cl[[2L]])[1L], error = function(e) NA)
    }
  }
  gsub("[\t\n]", " ", d)
}
in_frm <- function() {
  any(vapply(sys.calls(), function(cl) {
    fn <- tryCatch(deparse(cl[[1L]])[1L], error = function(e) "")
    fn %in% c("frm", "frmtmb::frm")
  }, NA))
}
diag_fit <- function(fit) {
  o <- list(nat = NA, nat_asym = NA, des = NA, des_how = NA, se_tier = NA,
            se_evr = NA, code = NA, grad = NA, at_max = NA)
  o$code <- fit$opt$convergence %||% NA
  cache <- fit$cache
  o$grad <- tryCatch(as.numeric(cache$grad_verdict$gmax %||%
                                  cache$conv_grad %||% NA)[1L],
                     error = function(e) NA)
  o$at_max <- isTRUE(cache$conv_at_max)
  an <- cache$se_fit_an %||% cache$se_analysis
  o$se_tier <- an$tier %||% NA
  if (length(an$ev)) o$se_evr <- min(an$ev) / max(abs(an$ev))
  pp <- fit$opt$par
  np <- length(pp)
  h <- tryCatch(ns$cert_flat_hessian(fit$obj, pp), error = function(e) NULL)
  if (!is.null(h$H) && all(is.finite(h$H))) {
    rd <- ns$cert_flat_read(h$H)
    o$nat <- rd$ratio; o$nat_asym <- rd$asym
    dz <- tryCatch(ns$cert_flat_design(fit, seq_len(np)),
                   error = function(e) NULL)
    if (!is.null(dz) && all(is.finite(dz$H))) {
      r2 <- ns$cert_flat_read(dz$H, dz$E)
      o$des_how <- "rich"
      if (!r2$run && isTRUE(r2$asym > ns$cert_flat_asym)) {
        Mf <- dz$M
        E0 <- abs(h$H - t(h$H)) / 2
        r2 <- ns$cert_flat_read(crossprod(Mf, h$H %*% Mf),
                                crossprod(abs(Mf), E0 %*% abs(Mf)))
        o$des_how <- "mhm"
      }
      o$des <- if (r2$run) r2$ratio else NA
    } else o$des_how <- "none"
  }
  o
}
emit <- function(kind, fit, lost = NULL) {
  d <- tryCatch(diag_fit(fit), error = function(e) list())
  lv <- tryCatch(fit$cert$level %||% NA, error = function(e) NA)
  rs <- tryCatch(paste(names(fit$cert$reasons), collapse = ";"),
                 error = function(e) NA)
  est <- tryCatch({
    if (length(lost)) {
      on <- ns$outer_par_names(fit)
      v <- fit$opt$par[match(names(lost), on)]
      paste(signif(v, 4), collapse = ",")
    } else NA
  }, error = function(e) NA)
  fam <- tryCatch(paste(vapply(fit$spec$responses, function(r)
    r$family$family %||% "?", ""), collapse = "+"), error = function(e) NA)
  fo <- tryCatch(gsub("\\s+", " ", paste(deparse(fit$call$formula %||%
                                                   fit$formula), collapse = "")),
                 error = function(e) NA)
  row <- c(kind, desc_now(), lv, rs,
           if (length(lost)) paste0(names(lost), "=", lost, collapse = ",")
           else "", est, fam, substr(fo, 1, 160),
           vapply(c("code", "grad", "at_max", "nat", "nat_asym", "des",
                    "des_how", "se_tier", "se_evr"), function(k) {
                      v <- d[[k]]
                      if (is.null(v) || !length(v)) "NA" else
                        if (is.numeric(v)) format(signif(v, 3)) else
                          as.character(v)
                    }, ""))
  cat(paste(row, collapse = "\t"), "\n", sep = "",
      file = Sys.getenv("CLREV_OUT"), append = TRUE)
}
tr$emit <- emit
tr$in_frm <- in_frm
if (!identical(a[5], "notrace")) {
suppressMessages(trace("se_report", where = ns, print = FALSE,
  exit = quote({
    .t <- get(".clrev", envir = globalenv())
    if (!.t$busy && exists("quiet", inherits = FALSE)) {
      .fl <- lost[!bnd & !quiet & lost == "flat"]
      if (length(.fl) && !.t$in_frm()) {
        .t$busy <- TRUE
        try(.t$emit("SELOST_LATE", fit, lost), silent = TRUE)
        .t$busy <- FALSE
      } else if (length(.fl)) {
        .t$pending <- c(.t$pending, list(lost))
      }
    }
  })))
suppressMessages(trace("frm", where = ns, print = FALSE,
  exit = quote({
    .t <- get(".clrev", envir = globalenv())
    if (!.t$busy) {
      .v <- tryCatch(returnValue(), error = function(e) NULL)
      .lost <- if (length(.t$pending)) .t$pending[[length(.t$pending)]]
      .t$pending <- NULL
      if (inherits(.v, "frmtmb") || is.list(.v) && !is.null(.v$cert)) {
        .t$busy <- TRUE
        .k <- if (length(.lost)) "SELOST_FIT" else "FIT"
        if (.k == "FIT") {
          try(cat(paste(c("FIT", .t$desc(), .v$cert$level %||% NA,
                      paste(names(.v$cert$reasons), collapse = ";")),
                    collapse = "\t"), "\n", sep = "",
              file = Sys.getenv("CLREV_OUT"), append = TRUE), silent = TRUE)
        } else try(.t$emit(.k, .v, .lost), silent = TRUE)
        .t$busy <- FALSE
      }
    }
  })))
tr$desc <- desc_now
}
res <- test_file(f, package = p, env = testthat::test_env(p),
                 reporter = "silent")
r <- as.data.frame(res)
for (t in res) for (x in t$results) {
  k <- if (inherits(x, "expectation_failure")) "FAIL" else
    if (inherits(x, "expectation_error")) "ERROR" else
      if (inherits(x, "expectation_warning")) "WARN" else NA
  if (!is.na(k)) cat("DETAIL ", k, " [", t$test, "] ",
                     substr(gsub("\n", " | ", conditionMessage(x)), 1, 400),
                     "\n", sep = "")
}
cat("RESULT ", basename(f), " pass=", sum(r$passed), " fail=", sum(r$failed),
    " err=", sum(r$error), " skip=", sum(r$skipped), " warn=", sum(r$warning),
    "\n", sep = "")
})
