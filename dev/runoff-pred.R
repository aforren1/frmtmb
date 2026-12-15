# Predictions of the run-off fixtures: fitted() and predict() NaN counts
# (per category for an ordinal fit) and the frmtmb_se_lost_prediction
# warning over 20 ulp draws.
#
# Usage: Rscript dev/runoff-pred.R <before|after> <out prefix>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
out <- a[2]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "frmtmb", format(packageVersion("frmtmb")), "RTMB",
    format(packageVersion("RTMB")), "brms", format(packageVersion("brms")),
    "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
ns <- asNamespace("frmtmb")
fx <- c(runoff_fixtures, list(
  # no exact 1: kappa runs off alone
  ordbeta_no1 = local({
    set.seed(3)
    x <- rnorm(200)
    y <- stats::plogis(0.3 + 0.5 * x + rnorm(200, 0, 0.8))
    y[1:20] <- 0
    function(k) {
      frm(y ~ x, family = ordbeta(),
          data = data.frame(y = y, x = x * (1 + 2e-15 * k)))
    }
  })), control_fixtures)
quiet <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) {
      w <<- c(w, class(x)[1])
      invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
se_of <- function(ft) {
  if (inherits(ft, "error")) return(NULL)
  # predict() of an ordinal fit gives the category probabilities alone
  if (!"Est.Error" %in% unlist(dimnames(ft))) return(NULL)
  if (length(dim(ft)) == 3L) ft[, "Est.Error", ] else
    matrix(ft[, "Est.Error"], ncol = 1L)
}
est_of <- function(ft) {
  if (length(dim(ft)) == 3L) ft[, "Estimate", ] else
    matrix(ft[, "Estimate"], ncol = 1L)
}
rows <- list()
keep0 <- list()
for (nm in names(fx)) {
  for (k in 0:19) {
    f <- quiet(fx[[nm]](k))$value
    if (inherits(f, "error")) {
      cat(nm, k, "FIT ERROR\n")
      next
    }
    ft <- quiet(fitted(f))
    pr <- quiet(predict(f))
    se <- se_of(ft$value)
    pse <- se_of(pr$value)
    rows[[length(rows) + 1L]] <- data.frame(
      fixture = nm, k = k, level = f$cert$level,
      fitted_nan = paste(colSums(!is.finite(se)), collapse = "/"),
      fitted_n = nrow(se),
      fitted_warn = "frmtmb_se_lost_prediction" %in% ft$w,
      predict_nan = if (is.null(pse)) {
        if (inherits(pr$value, "error")) "err" else "no SE"
      } else
        paste(colSums(!is.finite(pse)), collapse = "/"),
      predict_warn = "frmtmb_se_lost_prediction" %in% pr$w)
    if (k == 0L) keep0[[nm]] <- list(fit = f, ft = ft$value)
  }
}
tab <- do.call(rbind, rows)
write.table(tab, paste0(out, ".tsv"), sep = "\t", row.names = FALSE,
            quote = FALSE)
cat("\nfitted()/predict() NaN per category over 20 draws (counts of draws)\n")
for (nm in unique(tab$fixture)) {
  d <- tab[tab$fixture == nm, ]
  cat(sprintf("%-18s rows %d | levels %s | fitted %s | fitted warns %d | predict %s | predict warns %d\n",
              nm, d$fitted_n[1],
              paste(names(table(d$level)), table(d$level), sep = ":",
                    collapse = ","),
              paste(names(table(d$fitted_nan)), table(d$fitted_nan),
                    sep = " x", collapse = "; "),
              sum(d$fitted_warn),
              paste(names(table(d$predict_nan)), table(d$predict_nan),
                    sep = " x", collapse = "; "),
              sum(d$predict_warn)))
}
# draw 0: standard errors per row and category, for the after arm to read
se0 <- lapply(keep0, function(e) se_of(e$ft))
saveRDS(se0, paste0(out, "-se0.rds"))
# the moves of each prediction to the limit: dev/runoff-pred-held.R (a
# straight line along N leaves ordbeta's curved valley)
cat("PRED DONE\n")
