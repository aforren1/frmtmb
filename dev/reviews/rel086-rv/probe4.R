# Release review of 0.86.0: build the consolidation's filed LOW, an exact
# gp() at its white limit on a fit whose random slope autoscale centers,
# so the standard-error check may return prefit_cov() before se_edge_sd().
# One library per process.
#   Rscript dev/reviews/rel086-rv/probe4.R <lib>
args <- commandArgs(trailingOnly = TRUE)
lib <- args[[1]]
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")

said <- function(expr) {
  cls <- character(0)
  val <- withCallingHandlers(expr,
    message = function(m) {
      cls <<- c(cls, paste(class(m)[1:2], collapse = "/"))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      cls <<- c(cls, paste0("W:", class(w)[1L]))
      invokeRestart("muffleWarning")
    })
  list(value = val, said = cls)
}

# test-gp-exact-white.R's rows, plus a group with a slope far from zero
gpw_row <- function(rep, seed, G = 10L, off = 2000) {
  set.seed(7700 + 10 * rep + seed)
  xs <- sort(stats::runif(40, 0, 10))
  u <- stats::rnorm(40)
  x <- rep(xs, each = rep)
  y <- rep(u, each = rep) + 0.3 * stats::rnorm(40 * rep)
  n <- length(y)
  set.seed(99 + seed)
  g <- factor(sample(rep(seq_len(G), length.out = n)))
  z <- stats::rnorm(n)
  y <- y + 0.3 * z + stats::rnorm(G, 0, 0.5)[g] + stats::rnorm(G, 0, 0.3)[g] * z
  data.frame(x = x, y = y, g = g, x2 = off + z)
}

for (seed in c(2L, 4L, 1L, 3L, 5L, 6L)) {
  for (off in c(0, 2000)) {
    d <- gpw_row(3, seed, off = off)
    r <- said(frm(bf(y ~ gp(x) + x2 + (1 + x2 | g)), data = d))
    fit <- r$value
    sdr <- ns$sdr_of(fit)
    bk <- Filter(function(b) identical(b$covstruct, "gp"),
                 fit$frame$re_blocks)[[1]]
    om <- ns$outer_par_map(fit)
    thpos <- which(om$comp == "theta")[bk$theta_idx]
    se <- sqrt(diag(sdr$cov.fixed))[thpos]
    white <- tryCatch(ns$gp_exact_white(fit, bk), error = function(e) NA)
    h <- tryCatch(ns$fit_outer_hessian(fit), error = function(e) NULL)
    cat(sprintf("seed %d off %4.0f | code %s | %s | centered %s | white %s | gp theta %s | SE %s | se_lost %s\n",
                seed, off, fit$opt$convergence,
                if (length(r$said)) paste(unique(r$said), collapse = ",") else "none",
                isTRUE(h$centered), white,
                paste(signif(fit$opt$par[thpos], 4), collapse = " "),
                paste(signif(se, 4), collapse = " "),
                paste(sprintf("%s=%s", names(sdr$se_lost), sdr$se_lost),
                      collapse = ",")))
  }
}
cat("PROBE4 END\n")
