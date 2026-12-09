# Reviewer re-check 2: test-design-offset #18 and #20, where the lane says
# the full scan, not the quick path, is wrong. At each fit, in the
# `optimizer` system (as dev/dcond-measure-lib.R builds it): per
# direction the package-rule eigenvalue, the AD truth along T v (if no
# random effects), the quick-path c, the full-scan c (dcond_dir with no
# eigenvalue), and the curvature along v at each natural move 10, 1, ...
# 1e-9 (mean of 4 jitters), to see where the scan goes wrong.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({ library(frmtmb); library(testthat) })
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
source("dev/dcond-measure-lib.R")
options(width = 220)
want <- c(18L, 20L); .rv <- new.env(); .rv$n <- 0L
hand <- function(fit, id) {
  obj <- fit$obj; p0 <- fit$opt$par; np <- length(p0)
  gr <- function(p) as.numeric(obj$gr(p))
  Had <- if (!length(obj$env$random)) obj$he(p0)
  cat(sprintf("\n== %s np %d nre %d formula %s\n", id, np, length(obj$env$random),
              paste(deparse(fit$call$formula), collapse = "")))
  cat("p0:", signif(p0, 6), "\n")
  u <- rep_len(fit$par_units %||% 1, np)
  cs <- dcond_fn("opt_coords")(obj, fit$control$optimizer %||% "nlminb",
                               fit$cache$bounds %||% list(lower = -Inf, upper = Inf), fit$par_units)
  T <- if (!is.null(cs$basis)) cs$basis$M %*% diag(rep_len(cs$units %||% 1, np), np) else diag(u, np)
  grT <- function(r) drop(crossprod(T, gr(p0 + drop(T %*% r))))
  H <- dcond_fdH(grT, np)$H; ev <- eigen(H, symmetric = TRUE)
  for (k in seq_len(np)) {
    v <- ev$vectors[, k]; Tn <- sqrt(sum((T %*% v)^2)); tv <- drop(T %*% v)
    tr <- if (!is.null(Had)) sum(tv * (Had %*% tv)) else NA
    q <- dcond_dir(grT, v, Tn, ev$values[k], 0)
    f <- dcond_dir(grT, v, Tn, NA_real_, 0)
    moves <- 10^(1:-9)
    cc <- vapply(moves, function(m) { s <- m / Tn
      mean(vapply(1:4, function(j) { h <- s * (1 + 0.03 * j)
        sum(v * (grT(h * v) - grT(-h * v))) / (2 * h) }, 0)) }, 0)
    cat(sprintf("k %d lambda %.5g AD %.5g | quick c %.5g (%s) | full c %.5g u %.3g move %.2g (%s)\n",
                k, ev$values[k], tr, q$c, q$path, f$c, f$u, f$s * Tn, f$verdict))
    cat("   c at natural moves 1e1..1e-9:", paste(signif(cc, 4), collapse = " "), "\n")
  }
}
.hook <- function(fit) {
  if (!inherits(fit, "frmtmb_fit")) return(invisible(NULL))
  .rv$n <- .rv$n + 1L
  if (!.rv$n %in% want) return(invisible(NULL))
  saved <- dcond_fn("obj_state_save")(fit$obj)
  tryCatch(suppressWarnings(hand(fit, paste0("test-design-offset#", .rv$n))),
           error = function(e) cat("error:", conditionMessage(e), "\n"))
  dcond_fn("obj_state_restore")(fit$obj, saved)
  invisible(NULL)
}
suppressMessages(trace("frm", exit = quote(.hook(returnValue())), where = asNamespace("frmtmb"), print = FALSE))
r <- testthat::test_file("tests/testthat/test-design-offset.R", reporter = "silent", package = "frmtmb",
                         load_package = "none", stop_on_failure = FALSE)
cat("DONE\n")
