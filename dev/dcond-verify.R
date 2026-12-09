# Lane dcond (design round d089), punch round 1: check each "below"
# verdict a harm or resolve claim rests on, against a truth the
# instrument does not use (dev/reviews/2026-12-09-dcond.md, BLOCKER 2).
#
# Reruns one test file with frm() traced as dev/dcond-harvest.R does and,
# at the given fit indices (<file>#<k> as the harvest numbers them),
# measures the fit with dcond_measure() (version 2) and, for every
# direction of the named systems, compares the measured eigenvalue
# lambda with the curvature along T v from the AD Hessian (a fit without
# random effects) or from second differences of the OBJECTIVE at the
# largest step where three halvings agree to 2 percent. "confirmed" means
# the verdict and the truth agree on whether lambda is within 25 percent.
#
# Usage: Rscript dev/dcond-verify.R <test file> <comma idx> <comma systems> <out.tsv>
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
args <- commandArgs(TRUE)
src <- args[1L]
want <- as.integer(strsplit(args[2L], ",")[[1L]])
systems <- strsplit(args[3L], ",")[[1L]]
out <- args[4L]
suppressPackageStartupMessages({
  library(frmtmb)
  library(testthat)
})
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
source("dev/dcond-measure-lib.R")
options(width = 220)
label <- sub("[.]R$", "", basename(src))
.v <- new.env()
.v$n <- 0L
.v$rows <- list()

truth_obj <- function(fn, p0, w) {
  f0 <- fn(p0)
  d2 <- function(s) (fn(p0 + s * w) + fn(p0 - s * w) - 2 * f0) / s^2
  nw <- sqrt(sum(w^2))
  for (s in 10^seq(4, -8, by = -0.5) / nw) {
    a <- d2(s); b <- d2(s / 2); c4 <- d2(s / 4)
    if (all(is.finite(c(a, b, c4))) && b != 0 &&
          abs(a - b) <= 0.02 * abs(b) && abs(b - c4) <= 0.02 * abs(b)) {
      return(b)
    }
  }
  NA_real_
}

.verify_hook <- function(fit) {
  if (!inherits(fit, "frmtmb_fit")) return(invisible(NULL))
  .v$n <- .v$n + 1L
  if (!.v$n %in% want) return(invisible(NULL))
  id <- paste0(label, "#", .v$n)
  seed <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  res <- tryCatch(suppressWarnings(suppressMessages({
    obj <- fit$obj
    p0 <- fit$opt$par
    saved <- dcond_fn("obj_state_save")(obj)
    on.exit(dcond_fn("obj_state_restore")(obj, saved), add = TRUE)
    fn <- function(p) as.numeric(obj$fn(p))
    Had <- if (!length(obj$env$random)) obj$he(p0)
    m <- dcond_measure(fit, id)
    det <- attr(m, "detail")
    rr <- list()
    for (nm in intersect(systems, names(det))) {
      d <- det[[nm]]
      V <- attr(d, "V")
      T <- attr(d, "T")
      for (k in seq_len(nrow(d))) {
        w <- drop(T %*% V[, k])
        # the curvature along v at the package rule's own step, 1e-3 in
        # the system's coordinates (4 jitters): whether the step rule or
        # the matrix fails this direction
        cp <- mean(vapply(1:4, function(j) {
          s <- 1e-3 * (1 + 0.03 * j)
          a <- tryCatch(as.numeric(obj$gr(p0 + s * w)),
                        error = function(e) NA_real_)
          b <- tryCatch(as.numeric(obj$gr(p0 - s * w)),
                        error = function(e) NA_real_)
          sum(w * (a - b)) / (2 * s)
        }, 0))
        ct <- if (!is.null(Had)) sum(w * (Had %*% w)) else truth_obj(fn, p0, w)
        tv <- if (!is.finite(ct)) "unknown" else
          if (abs(d$lambda[k] - ct) <= 0.25 * abs(ct)) "lambda right" else
            "lambda wrong"
        rr[[length(rr) + 1L]] <- data.frame(
          id = id, system = nm, k = k, lambda = signif(d$lambda[k], 4),
          c = signif(d$c[k], 4), truth = signif(ct, 4),
          truth_from = if (!is.null(Had)) "ad" else "objective",
          step_s = signif(d$s[k], 3), natural_move = signif(d$s[k] * sqrt(sum(w^2)), 3),
          pkg_move = signif(1e-3 * sqrt(sum(w^2)), 3),
          c_pkg = signif(cp, 4),
          repeats = d$repeats[k], verdict = d$verdict[k], truth_verdict = tv,
          confirmed = if (tv == "unknown") NA else
            (d$verdict[k] == "resolved") == (tv == "lambda right") |
              (d$verdict[k] == "flat"))
      }
    }
    do.call(rbind, rr)
  })), error = function(e) data.frame(id = id, system = NA, k = NA,
                                       verdict = paste("error:", conditionMessage(e))))
  if (!is.null(seed)) assign(".Random.seed", seed, envir = globalenv())
  .v$rows[[id]] <- res
  print(res, row.names = FALSE)
  invisible(NULL)
}
suppressMessages(trace("frm", exit = quote(.verify_hook(returnValue())),
                       where = asNamespace("frmtmb"), print = FALSE))
r <- tryCatch(testthat::test_file(src, reporter = "silent", package = "frmtmb",
                                  load_package = "none", stop_on_failure = FALSE),
              error = function(e) NULL)
all <- do.call(rbind, lapply(.v$rows, function(x) {
  for (nm in setdiff(names(.v$rows[[1L]]), names(x))) x[[nm]] <- NA
  x[, names(.v$rows[[1L]])]
}))
utils::write.table(all, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("DONE", src, "fits seen", .v$n, "\n")
