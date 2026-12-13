# Lane dcond (design round d089), punch round 2: is a "coordinates" harm
# a harm of the coordinates, or of steps that spread their error through
# the matrix? (dev/reviews/2026-12-09-dcond.md, Re-check 1, MAJOR.)
#
# Reruns one test file with frm() traced and, at the given fit indices,
# takes the candidate system's map T exactly as dcond_measure() builds it
# (version 2; a candidate stored as a copy of an earlier system is read
# under that name), then:
#   package-rule matrix  dcond_fdH() in the candidate's coordinates, as
#                        the harvest measured it
#   natural-step matrix  the same matrix with every column stepped by a
#                        natural move of 1e-4: s_i = 1e-4 / |T e_i|
# and compares each eigenvalue of each matrix with the truth along its own
# eigenvector: the AD Hessian (a fit without random effects) or second
# differences of the objective at the largest step where three halvings
# agree to 2 percent. An eigenvalue is right within 25 percent. R = 10 n
# eps max|lambda| is the matrix's rounding resolution, reported beside
# each truth: a curvature below R is not one a matrix in these
# coordinates can hold, whatever its steps.
#
# A fit's harm is "coordinates" only if the natural-step matrix is still
# wrong on some direction whose truth is known (dev/dcond-harm.R reads
# this); else the step rule spread its error.
#
# Usage: Rscript dev/dcond-rebuild.R <test file> <comma idx> <comma cand> <out.tsv>
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
args <- commandArgs(TRUE)
src <- args[1L]
want <- as.integer(strsplit(args[2L], ",")[[1L]])
cands <- strsplit(args[3L], ",")[[1L]]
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

rebuild <- function(fit, id) {
  obj <- fit$obj
  p0 <- fit$opt$par
  np <- length(p0)
  gr <- function(p) as.numeric(obj$gr(p))
  fn <- function(p) as.numeric(obj$fn(p))
  Had <- if (!length(obj$env$random)) obj$he(p0)
  m <- dcond_measure(fit, id)
  det <- attr(m, "detail")
  rr <- list()
  for (cand in cands) {
    nm <- cand
    if (is.null(det[[nm]])) {
      sa <- m$same_as[m$system == cand]
      if (length(sa) && !is.na(sa)) nm <- sa
    }
    T <- attr(det[[nm]], "T")
    if (is.null(T)) next
    grT <- function(r) drop(crossprod(T, gr(p0 + drop(T %*% r))))
    truth_of <- function(v) {
      w <- drop(T %*% v)
      if (!is.null(Had)) sum(w * (Had %*% w)) else truth_obj(fn, p0, w)
    }
    H <- dcond_fdH(grT, np)$H
    Hn <- matrix(NA_real_, np, np)
    for (i in seq_len(np)) {
      s <- 1e-4 / sqrt(sum(T[, i]^2))
      e <- numeric(np)
      e[i] <- s
      Hn[, i] <- (grT(e) - grT(-e)) / (2 * s)
    }
    Hn <- (Hn + t(Hn)) / 2
    for (which in c("package", "natural")) {
      M <- if (which == "package") H else Hn
      if (!all(is.finite(M))) {
        rr[[length(rr) + 1L]] <- data.frame(id = id, candidate = cand,
          system_read = nm, matrix = which, k = NA, lambda = NA, truth = NA,
          R = NA, right = NA)
        next
      }
      ev <- eigen(M, symmetric = TRUE)
      R <- 10 * np * .Machine$double.eps * max(abs(ev$values))
      for (k in seq_len(np)) {
        tr <- truth_of(ev$vectors[, k])
        rr[[length(rr) + 1L]] <- data.frame(
          id = id, candidate = cand, system_read = nm, matrix = which, k = k,
          lambda = signif(ev$values[k], 4), truth = signif(tr, 4),
          R = signif(R, 3),
          right = if (is.finite(tr)) abs(ev$values[k] - tr) <= 0.25 * abs(tr) else NA)
      }
    }
  }
  fn(p0)
  do.call(rbind, rr)
}

.hook <- function(fit) {
  if (!inherits(fit, "frmtmb_fit")) return(invisible(NULL))
  .v$n <- .v$n + 1L
  if (!.v$n %in% want) return(invisible(NULL))
  id <- paste0(label, "#", .v$n)
  seed <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  saved <- dcond_fn("obj_state_save")(fit$obj)
  r <- tryCatch(suppressWarnings(suppressMessages(rebuild(fit, id))),
                error = function(e) {
                  data.frame(id = id, candidate = NA, system_read = NA,
                             matrix = paste("error:", conditionMessage(e)),
                             k = NA, lambda = NA, truth = NA, R = NA,
                             right = NA)
                })
  dcond_fn("obj_state_restore")(fit$obj, saved)
  if (!is.null(seed)) assign(".Random.seed", seed, envir = globalenv())
  .v$rows[[id]] <- r
  print(r, row.names = FALSE)
  invisible(NULL)
}
suppressMessages(trace("frm", exit = quote(.hook(returnValue())),
                       where = asNamespace("frmtmb"), print = FALSE))
invisible(tryCatch(testthat::test_file(src, reporter = "silent",
                                       package = "frmtmb",
                                       load_package = "none",
                                       stop_on_failure = FALSE),
                   error = function(e) NULL))
all <- do.call(rbind, .v$rows)
utils::write.table(all, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("DONE", src, "fits seen", .v$n, "rebuilt", length(.v$rows), "\n")
