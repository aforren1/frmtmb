# Reviewer (d089 dcond): hand check of "harm" fits. Re-runs one test file
# with frm() traced as dev/dcond-harvest.R does, and at the chosen fit
# indices (the lane's ids <file>#<k>) measures, in the lane's `units`,
# `optimizer` and candidate (`jacobi_start` or `white_start`) systems,
# built exactly as dev/dcond-measure-lib.R builds them:
#   lambda    eigenvalues of the FD Hessian at h = 1e-3 (the lane's)
#   fl_e,fl_d the lane's two floor parts (|v|'E|v| and |c(h) - c(h/2)|)
#   noise     sd of the curvature along v over 20 step jitters
#             h (1 + j 1e-3) (rounding alone)
#   truth     the curvature along T v from the OBJECTIVE, second
#             differences at the step s (scanned 1e-7..1e2 in r) where two
#             halvings agree to 2 %, or the AD Hessian for a fit without
#             random effects
#   acc       |lambda - truth| / |truth|
#   best      the curvature along v from gradient differences at steps
#             1e-2, 1e-4, 1e-5 (is the system's failure the step's?)
# Usage: Rscript dev/dcond-rev-hand.R <test file> <comma idx> <system> <out>
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
args <- commandArgs(TRUE)
src <- args[1L]; want <- as.integer(strsplit(args[2L], ",")[[1L]])
cand <- args[3L]; out <- args[4L]
suppressPackageStartupMessages({ library(frmtmb); library(testthat) })
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
source("dev/dcond-measure-lib.R")
options(width = 220)
.rv <- new.env(); .rv$n <- 0L; .rv$res <- list()
label <- sub("[.]R$", "", basename(src))

hand <- function(fit, id) {
  obj <- fit$obj; p0 <- fit$opt$par; np <- length(p0)
  gr <- function(p) as.numeric(obj$gr(p))
  fn <- function(p) as.numeric(obj$fn(p))
  f0 <- fn(p0)
  u <- rep_len(fit$par_units %||% 1, np)
  optimizer <- fit$control$optimizer %||% "nlminb"
  bounds <- if (is.environment(fit$cache) && !is.null(fit$cache$bounds)) fit$cache$bounds else list(lower = -Inf, upper = Inf)
  cs <- tryCatch(dcond_fn("opt_coords")(obj, optimizer, bounds, fit$par_units), error = function(e) NULL)
  T_opt <- if (!is.null(cs$basis)) cs$basis$M %*% diag(rep_len(cs$units %||% 1, np), np) else
    if (identical(optimizer, "optim") || is.function(optimizer)) diag(1, np) else diag(u, np)
  ps <- obj$par
  Hs <- dcond_fdH(function(r) gr(ps + r), np)$H
  d <- abs(diag(Hs)); d[!is.finite(d) | d == 0] <- 1
  T_js <- diag(1 / sqrt(d), np)
  es <- eigen(Hs, symmetric = TRUE)
  a <- pmax(abs(es$values), max(abs(es$values)) * 1e-12)
  T_ws <- es$vectors %*% diag(1 / sqrt(a), np)
  Had <- if (!length(obj$env$random)) tryCatch(obj$he(p0), error = function(e) NULL)
  systems <- list(units = diag(u, np), optimizer = T_opt,
                  cand = if (cand == "jacobi_start") T_js else T_ws)
  cat(sprintf("\n== %s np %d nre %d | start==opt: %s | max|p_start - p_opt| %.3g\n", id, np,
              length(obj$env$random), isTRUE(all.equal(unname(ps), unname(p0))),
              max(abs(ps - p0))))
  rows <- list()
  for (nm in names(systems)) {
    T <- systems[[nm]]
    grT <- function(r) drop(crossprod(T, gr(p0 + drop(T %*% r))))
    fr <- function(r) fn(p0 + drop(T %*% r))
    m <- dcond_fdH(grT, np, 1e-3)
    if (!all(is.finite(m$H))) { cat(nm, ": FD Hessian not finite\n"); next }
    ev <- eigen(m$H, symmetric = TRUE)
    for (k in seq_len(np)) {
      v <- ev$vectors[, k]; lam <- ev$values[k]
      a <- abs(v); fl_e <- sum(a * (m$E %*% a))
      cs_ <- function(s) sum(v * (grT(s * v) - grT(-s * v))) / (2 * s)
      fl_d <- abs(cs_(1e-3) - cs_(5e-4))
      nz <- stats::sd(vapply(1:20, function(j) cs_(1e-3 * (1 + j * 1e-3)), 0))
      # objective-based directional curvature
      truth <- NA_real_; s_used <- NA_real_
      if (!is.null(Had)) {
        tv <- drop(T %*% v); truth <- sum(tv * (Had %*% tv)); s_used <- 0
      } else {
        cf <- function(s) (fr(s * v) + fr(-s * v) - 2 * f0) / s^2
        for (s in 10^seq(2, -7, by = -0.5)) {
          c1 <- tryCatch(cf(s), error = function(e) NA); c2 <- tryCatch(cf(s / 2), error = function(e) NA)
          c3 <- tryCatch(cf(s / 4), error = function(e) NA)
          if (all(is.finite(c(c1, c2, c3))) && abs(f0 - fr(s * v)) > 1e-7 &&
              abs(c1 - c2) <= 0.02 * abs(c2) && abs(c2 - c3) <= 0.02 * abs(c3)) {
            truth <- c3; s_used <- s / 4; break
          }
        }
      }
      alt <- vapply(c(1e-2, 1e-4, 1e-5), function(s) tryCatch(cs_(s), error = function(e) NA), 0)
      rows[[length(rows) + 1L]] <- data.frame(
        id = id, system = nm, k = k, lambda = signif(lam, 3), fl_e = signif(fl_e, 3),
        fl_d = signif(fl_d, 3), lane_below = !(abs(lam) > max(fl_e, fl_d)),
        noise = signif(nz, 3), truth = signif(truth, 3), s_truth = s_used,
        acc = signif(abs(lam - truth) / abs(truth), 3),
        c_1e2 = signif(alt[1], 3), c_1e4 = signif(alt[2], 3), c_1e5 = signif(alt[3], 3),
        natstep = signif(1e-3 * sqrt(sum((T %*% v)^2)), 3))
    }
  }
  o <- do.call(rbind, rows)
  print(o, row.names = FALSE)
  for (nm in unique(o$system)) {
    x <- o[o$system == nm, ]
    cat(sprintf("  %-9s lane: %s | accurate to 50%% in every direction: %s | worst acc %.3g\n", nm,
                if (any(x$lane_below)) "BELOW" else "resolved",
                all(is.finite(x$acc) & x$acc < 0.5), max(x$acc)))
  }
  obj$fn(p0)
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
