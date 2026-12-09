# Reviewer re-check 1 (d089 dcond): hand check of version 2 harm classes
# (dev/dcond-out/harm.tsv). Reruns one test file with frm() traced and,
# at the chosen fit indices, builds the candidate system exactly as
# dev/dcond-measure-lib.R (v2) does, then per eigen-direction of the
# package-rule matrix (dcond_fdH):
#   lambda    its eigenvalue
#   truth     AD Hessian along T v (no RE) or objective second
#             differences at the largest step where three halvings agree
#             to 2 %
#   c_pkg     curvature along v at the package step 1e-3 in r (4 jitters)
# and the matrix REBUILT with each column's step a natural move of 1e-4
# (s_i = 1e-4 / |T e_i|): its eigenvalues against the truth along its own
# vectors. If the rebuilt matrix is right where the package-rule one is
# wrong, the candidate's coordinates hold the curvature and the step is
# what fails, whatever c_pkg says along one direction.
# Usage: Rscript dev/dcond-rev-hand2.R <test file> <idx,idx> <cand,cand> <out>
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
args <- commandArgs(TRUE)
src <- args[1L]; want <- as.integer(strsplit(args[2L], ",")[[1L]])
cands <- strsplit(args[3L], ",")[[1L]]; out <- args[4L]
suppressPackageStartupMessages({ library(frmtmb); library(testthat) })
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
source("dev/dcond-measure-lib.R")
options(width = 220)
.rv <- new.env(); .rv$n <- 0L; .rv$res <- list()
label <- sub("[.]R$", "", basename(src))

truth_obj <- function(fn, f0, p0, tv) {
  cf <- function(s) (fn(p0 + s * tv) + fn(p0 - s * tv) - 2 * f0) / s^2
  for (s in 10^seq(2, -7, by = -0.5)) {
    c1 <- tryCatch(cf(s), error = function(e) NA); c2 <- tryCatch(cf(s / 2), error = function(e) NA)
    c3 <- tryCatch(cf(s / 4), error = function(e) NA)
    if (all(is.finite(c(c1, c2, c3))) && abs(f0 - fn(p0 + s * tv)) > 1e-7 &&
        abs(c1 - c2) <= 0.02 * abs(c2) && abs(c2 - c3) <= 0.02 * abs(c3)) return(c3)
  }
  NA_real_
}
hand <- function(fit, id) {
  obj <- fit$obj; p0 <- fit$opt$par; np <- length(p0)
  gr <- function(p) as.numeric(obj$gr(p)); fn <- function(p) as.numeric(obj$fn(p))
  f0 <- fn(p0)
  Had <- if (!length(obj$env$random)) tryCatch(obj$he(p0), error = function(e) NULL)
  ps <- obj$par
  Ts <- list()
  if ("jacobi_start" %in% cands) {
    axs <- dcond_axes(gr, ps, np); axs[!is.finite(axs)] <- 1
    Ts$jacobi_start <- diag(1 / sqrt(axs), np)
  }
  if ("white_start" %in% cands) {
    Hs <- dcond_fdH(function(r) gr(ps + r), np)$H
    es <- eigen(Hs, symmetric = TRUE)
    a <- pmax(abs(es$values), max(abs(es$values)) * 1e-12)
    Ts$white_start <- es$vectors %*% diag(1 / sqrt(a), np)
  }
  rows <- list()
  for (nm in names(Ts)) {
    T <- Ts[[nm]]
    grT <- function(r) drop(crossprod(T, gr(p0 + drop(T %*% r))))
    truth_of <- function(v) {
      tv <- drop(T %*% v)
      if (!is.null(Had)) sum(tv * (Had %*% tv)) else truth_obj(fn, f0, p0, tv)
    }
    H <- dcond_fdH(grT, np)$H
    ev <- eigen(H, symmetric = TRUE)
    # rebuilt at natural moves of 1e-4 per column
    Hn <- matrix(NA_real_, np, np)
    for (i in seq_len(np)) {
      s <- 1e-4 / sqrt(sum(T[, i]^2)); e <- numeric(np); e[i] <- s
      Hn[, i] <- (grT(e) - grT(-e)) / (2 * s)
    }
    Hn <- (Hn + t(Hn)) / 2
    en <- eigen(Hn, symmetric = TRUE)
    for (k in seq_len(np)) {
      v <- ev$vectors[, k]
      cpk <- mean(vapply(1:4, function(j) { s <- 1e-3 * (1 + 0.03 * j)
        sum(v * (grT(s * v) - grT(-s * v))) / (2 * s) }, 0))
      tr <- truth_of(v)
      vn <- en$vectors[, k]; trn <- truth_of(vn)
      rows[[length(rows) + 1L]] <- data.frame(
        id = id, cand = nm, k = k, lambda = signif(ev$values[k], 3), truth = signif(tr, 3),
        lam_ok = abs(ev$values[k] - tr) <= 0.25 * abs(tr), c_pkg = signif(cpk, 3),
        cpkg_ok = abs(cpk - tr) <= 0.25 * abs(tr), pkg_move = signif(1e-3 * sqrt(sum((T %*% v)^2)), 3),
        lam_nat = signif(en$values[k], 3), truth_nat = signif(trn, 3),
        nat_ok = abs(en$values[k] - trn) <= 0.25 * abs(trn))
    }
  }
  o <- do.call(rbind, rows)
  cat(sprintf("\n== %s np %d nre %d | max|p_start - p_opt| %.3g\n", id, np,
              length(obj$env$random), max(abs(ps - p0))))
  print(o, row.names = FALSE)
  for (nm in unique(o$cand)) {
    x <- o[o$cand == nm, ]
    cat(sprintf("  %-12s package-rule matrix: %d/%d eigenvalues right | c_pkg right on %d of the %d wrong | natural-step matrix: %d/%d right\n",
                nm, sum(x$lam_ok, na.rm = TRUE), nrow(x), sum(x$cpkg_ok & !x$lam_ok, na.rm = TRUE),
                sum(!x$lam_ok, na.rm = TRUE), sum(x$nat_ok, na.rm = TRUE), nrow(x)))
  }
  fn(p0)
  o
}
.hook <- function(fit) {
  if (!inherits(fit, "frmtmb_fit")) return(invisible(NULL))
  .rv$n <- .rv$n + 1L
  if (!.rv$n %in% want) return(invisible(NULL))
  id <- paste0(label, "#", .rv$n)
  seed <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  saved <- dcond_fn("obj_state_save")(fit$obj)
  r <- tryCatch(suppressWarnings(suppressMessages(hand(fit, id))),
                error = function(e) { cat(id, "error:", conditionMessage(e), "\n"); NULL })
  dcond_fn("obj_state_restore")(fit$obj, saved)
  if (!is.null(seed)) assign(".Random.seed", seed, envir = globalenv())
  .rv$res[[id]] <- r
  invisible(NULL)
}
suppressMessages(trace("frm", exit = quote(.hook(returnValue())),
                       where = asNamespace("frmtmb"), print = FALSE))
r <- testthat::test_file(src, reporter = "silent", package = "frmtmb",
                         load_package = "none", stop_on_failure = FALSE)
cat("\nfits seen", .rv$n, "\n")
saveRDS(.rv$res, out)
cat("DONE\n")
