# The level of the fits that carry an ord_degenerate record, on rellib-r31.
# Arm "A": the build as it is. Arm "B": the same build with the verdict of
# mixture_ord_degenerate_check() put back as it was before the record
# (a plain warning where neither ord_unplaced condition holds), so the
# level read is the level those fits had without it, flat test included.
# Each top-level frm() call is numbered and its arguments kept; a fit the
# check named is marked in its cache. After the file, one line per marked
# fit with the level read from its records (as dev/rel089-flatfix/r5's
# trace does). Arm A also saves the marked fits' arguments for the 0.88.0
# replay (dev/runoff-ordeg088.R).
#
# Arm "L": arm A on the lane build (wt-runoff-lib ahead of rellib-r31).
# Arms A and L mark both ordinal-mixture reasons, ord_degenerate and
# ord_unplaced, by name.
#
# Usage: Rscript dev/runoff-ordeg.R <A|B|L> <package> <test file> <out prefix>
local({
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]; pkg <- a[2]; f <- a[3]; out <- a[4]
.libPaths(c(if (arm == "L") "C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
mk <- "C:/Users/adf44/Documents/.R/Makevars.win"
if (!nzchar(Sys.getenv("R_MAKEVARS_USER")) && file.exists(mk)) {
  Sys.setenv(R_MAKEVARS_USER = mk)
}
suppressMessages(library(testthat))
TR <- new.env()
TR$depth <- 0L; TR$k <- 0L; TR$fits <- list(); TR$args <- list()
TR$ntag <- 0L; TR$tagdepth <- integer(0)
mark <- function(fit, what) {
  TR$ntag <- TR$ntag + 1L
  # the depth and the number of the top-level frm() call it fell in
  TR$tagdepth <- c(TR$tagdepth, paste0(TR$depth, "@", TR$k))
  if (is.environment(fit$cache)) {
    assign(".ordeg", c(get0(".ordeg", fit$cache, inherits = FALSE),
                       paste0(what, if (TR$depth == 0L) "@deferred" else
                         "@fit")), envir = fit$cache)
  }
}
setHook(packageEvent("frmtmb", "onLoad"), function(...) {
  ns <- asNamespace("frmtmb")
  if (arm == "B") {
    n <- 0L
    walk <- function(e) {
      if (is.call(e) && identical(e[[1]], as.name("cert_signal")) &&
          length(e) >= 3L && is.call(e[[3]]) &&
          identical(e[[3]][[1]], as.name("if"))) {
        n <<- n + 1L
        return(bquote(if (.(e[[3]][[2]])) {
          cert_signal(msg, "ord_unplaced", pars = held)
        } else {
          .(mark)(fit, "plain")
          frm_warning(msg, call. = FALSE)
        }))
      }
      if (is.call(e)) {
        for (i in seq_along(e)) if (!is.null(e[[i]])) e[[i]] <- walk(e[[i]])
      }
      e
    }
    fn <- get("mixture_ord_degenerate_check", ns)
    body(fn) <- walk(body(fn))
    stopifnot(n == 1L)
    utils::assignInNamespace("mixture_ord_degenerate_check", fn, ns = ns)
  } else {
    trace("mixture_ord_degenerate_check", where = ns, print = FALSE,
          tracer = bquote(assign("curfit", fit, envir = .(TR))))
    trace("cert_signal", where = ns, print = FALSE, tracer = bquote({
      if (reason %in% c("ord_degenerate", "ord_unplaced")) {
        .(mark)(.(TR)$curfit, reason)
      }
    }))
  }
  trace("frm", where = ns, print = FALSE, tracer = bquote({
    .tr <- .(TR)
    .top <- .tr$depth == 0L
    if (.top) {
      .tr$k <- .tr$k + 1L
      .args <- list()
      for (.nm in names(formals(get("frm", envir = asNamespace("frmtmb"))))) {
        if (!eval(call("missing", as.name(.nm)))) {
          .args[.nm] <- list(get(.nm))
        }
      }
      .tr$args[[.tr$k]] <- list(
        args = .args,
        seed = get0(".Random.seed", globalenv(), inherits = FALSE),
        opts = options()[grep("^frmtmb", names(options()))])
    }
    .myk <- .tr$k
    .tr$depth <- .tr$depth + 1L
  }), exit = bquote({
    .tr <- .(TR)
    .tr$depth <- .tr$depth - 1L
    if (.top) {
      .rv <- returnValue(NULL)
      if (!is.null(.rv)) .tr$fits[[.myk]] <- .rv
    }
  }))
})
suppressMessages(library(pkg, character.only = TRUE))
cat("RTMB ", as.character(utils::packageVersion("RTMB")), "; frmtmb ",
    as.character(utils::packageVersion("frmtmb")), " ",
    dirname(find.package("frmtmb")), "; brms ",
    as.character(utils::packageVersion("brms")), "; arm ", arm, "\n",
    sep = "")
res <- test_file(f, package = pkg, env = testthat::test_env(pkg),
                 reporter = "silent")
for (t in res) for (x in t$results) {
  if (inherits(x, c("expectation_failure", "expectation_error"))) {
    cat("DETAIL\t", t$test, "\t",
        substr(gsub("[\r\n\t]+", " | ", conditionMessage(x)), 1, 300),
        "\n", sep = "")
  }
}
r <- as.data.frame(res)
cat("RESULT ", basename(f), " pass=", sum(r$passed), " fail=",
    sum(r$failed), " err=", sum(r$error), " skip=", sum(r$skipped), "\n",
    sep = "")
ns <- asNamespace("frmtmb")
keep <- list()
nfound <- 0L
for (k in seq_along(TR$fits)) {
  fit <- TR$fits[[k]]
  if (is.null(fit) || !is.environment(fit$cache)) next
  tag <- get0(".ordeg", fit$cache, inherits = FALSE)
  if (is.null(tag)) next
  nfound <- nfound + length(tag)
  recs <- c(fit$cert$reasons, fit$cache$cert_late)
  # the certificate's records are named by reason; the late ones carry it
  rs <- c(names(fit$cert$reasons),
          vapply(fit$cache$cert_late, `[[`, "", "reason"))
  lv <- ns$cert_level_of(recs)
  lv0 <- ns$cert_level_of(recs[rs != "ord_degenerate"])
  cat("FIT\t", basename(f), "\t", k, "\t", paste(tag, collapse = ","),
      "\t", lv, "\t", lv0, "\t", paste(rs, collapse = ","), "\t",
      length(fit$cache$fit_end_deferred), "\n", sep = "")
  keep[[length(keep) + 1L]] <- c(list(file = basename(f), k = k, tag = tag),
                                  TR$args[[k]])
}
cat("TAGS ", basename(f), " events=", TR$ntag, " on stored fits=", nfound,
    " depths=", paste(TR$tagdepth, collapse = ","), "\n", sep = "")
if (arm == "A") saveRDS(keep, paste0(out, ".rds"))
})
