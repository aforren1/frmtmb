# Short check of the 0.86.0 fix round. One part per process.
#   Rscript dev/reviews/rel086-rv/probe5.R <part> <lib>
# Parts:
#   M  test-gp-exact-white.R as built, then with prefit_cov_gp_white()
#      replaced by function(fit, pc) pc (the fix removed)
#   X  seed 4 and 6 of probe4.R, offset 2000: what summary(), ranef(),
#      predict() and confint() say after the fix; and the approximate
#      gp(x, k = ) on the same rows, offset 0 and 2000
args <- commandArgs(trailingOnly = TRUE)
part <- args[[1]]
lib <- args[[2]]
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    as.character(packageVersion("frmtmb")), "part", part, "\n")
ns <- asNamespace("frmtmb")
tree <- "C:/Users/adf44/source/r/frmtmb-wt-rel086"

said <- function(expr) {
  cls <- character(0)
  val <- withCallingHandlers(expr,
    message = function(m) {
      cls <<- c(cls, paste(class(m)[1:2], collapse = "/"))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      cls <<- c(cls, paste0("W:", class(w)[1L], " ",
                            substr(conditionMessage(w), 1, 60)))
      invokeRestart("muffleWarning")
    })
  list(value = val, said = cls)
}

if (part == "M") {
  suppressPackageStartupMessages(library(testthat))
  f <- file.path(tree, "tests/testthat/test-gp-exact-white.R")
  run <- function(lab) {
    r <- as.data.frame(testthat::test_file(
      f, package = "frmtmb", env = testthat::test_env("frmtmb"),
      reporter = "silent", load_package = "none"))
    cat(sprintf("M %s | pass %d fail %d err %d skip %d\n", lab,
                sum(r$passed), sum(r$failed), sum(r$error),
                sum(r$skipped)))
    bad <- r$test[r$failed > 0 | r$error]
    if (length(bad)) cat("  failing:", bad, sep = "\n    ")
  }
  run("as built")
  unlockBinding("prefit_cov_gp_white", ns)
  assign("prefit_cov_gp_white", function(fit, pc) pc, envir = ns)
  lockBinding("prefit_cov_gp_white", ns)
  run("fix removed")
}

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

gp_se <- function(fit) {
  sdr <- ns$sdr_of(fit)
  bk <- Filter(function(b) b$covstruct %in% c("gp", "hsgp"),
               fit$frame$re_blocks)[[1]]
  om <- ns$outer_par_map(fit)
  thpos <- which(om$comp == "theta")[bk$theta_idx]
  list(se = sqrt(diag(sdr$cov.fixed))[thpos],
       lost = paste(sprintf("%s=%s", names(sdr$se_lost), sdr$se_lost),
                    collapse = ","), cs = bk$covstruct)
}

if (part == "X") {
  for (seed in c(4L, 6L)) {
    d <- gpw_row(3, seed, off = 2000)
    r <- said(frm(bf(y ~ gp(x) + x2 + (1 + x2 | g)), data = d))
    fit <- r$value
    s <- gp_se(fit)
    cat(sprintf("X exact seed %d off 2000 | frm %s | SE %s | %s\n", seed,
                paste(unique(r$said), collapse = ","),
                paste(signif(s$se, 4), collapse = " "), s$lost))
    sm <- said(summary(fit))
    cat("  summary:", paste(unique(sm$said), collapse = " ; "), "\n")
    rf <- said(ranef(fit))
    ee <- rf$value$g[, "Est.Error", ]
    cat("  ranef route", ns$re_cov_ctx(fit)$route, "| Est.Error finite",
        all(is.finite(ee)), "|", paste(unique(rf$said), collapse = " ; "),
        "\n")
    set.seed(1)
    pr <- said(predict(fit, ndraws = 500, summary = FALSE))
    cat("  predict finite", all(is.finite(pr$value)), "|",
        paste(unique(pr$said), collapse = " ; "), "\n")
    ci <- said(confint(fit))
    cat("  confint rows NaN:", sum(!is.finite(ci$value[, 1])), "of",
        nrow(ci$value), "|", paste(unique(ci$said), collapse = " ; "), "\n")
  }
  for (seed in c(4L, 6L)) {
    for (off in c(0, 2000)) {
      d <- gpw_row(3, seed, off = off)
      r <- said(frm(bf(y ~ gp(x, k = 20) + x2 + (1 + x2 | g)), data = d))
      fit <- r$value
      s <- gp_se(fit)
      h <- tryCatch(ns$fit_outer_hessian(fit), error = function(e) NULL)
      cat(sprintf("X approx k20 seed %d off %4.0f | centered %s | frm %s | %s SE %s | %s\n",
                  seed, off, isTRUE(h$centered),
                  paste(unique(r$said), collapse = ","), s$cs,
                  paste(signif(s$se, 4), collapse = " "), s$lost))
    }
  }
}
cat("PROBE5 END", part, "\n")
