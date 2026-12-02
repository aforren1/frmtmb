# Lane smallsilent, item 6254: coverage of the realized mean at an
# OBSERVED level by the Wald band and the boot band, on the design of
# dev/reviews/parity2-short-obslevel.R (30 groups of 2 rows, sd_g 1,
# sigma 2, mu = 1 + 0.5 x + b_g), level 10, x = -1 and 0 and 1, 95
# percent bands. Data seeds 1..nrep; boot = nboot, seed = rep.
#   Rscript dev/smallsilent-ce-cover.R <base|lane> [nrep] [nboot]
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
nrep <- if (length(a) > 1) as.integer(a[2]) else 100L
nb <- if (length(a) > 2) as.integer(a[3]) else 200L
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "nrep", nrep, "nboot", nb, "\n")
ic <- list(x = c(-1, 0, 1))
cov_w <- cov_b <- matrix(NA, nrep, 3)
rw <- rb <- matrix(NA_real_, nrep, 3)
t0 <- proc.time()[["elapsed"]]
for (r in seq_len(nrep)) {
  set.seed(r)
  d <- data.frame(x = rnorm(60), g = factor(rep(1:30, each = 2)))
  b <- rnorm(30)
  d$y <- 1 + 0.5 * d$x + b[d$g] + rnorm(60, sd = 2)
  truth <- 1 + 0.5 * ic$x + b[10]
  f <- tryCatch(suppressWarnings(suppressMessages(
    frm(bf(y ~ x + (1 | g)), family = gaussian(), data = d))),
    error = function(e) NULL)
  if (is.null(f)) next
  cw <- tryCatch(suppressWarnings(conditional_effects(
    f, "x", re_formula = NULL, int_conditions = ic,
    conditions = data.frame(g = "10")))$x, error = function(e) NULL)
  cb <- tryCatch(suppressWarnings(suppressMessages(conditional_effects(
    f, "x", re_formula = NULL, int_conditions = ic, band = "boot",
    boot = nb, seed = r, conditions = data.frame(g = "10"))))$x,
    error = function(e) NULL)
  if (!is.null(cw)) {
    cov_w[r, ] <- cw$lower__ <= truth & truth <= cw$upper__
    rw[r, ] <- cw$upper__ - cw$lower__
  }
  if (!is.null(cb)) {
    cov_b[r, ] <- cb$lower__ <= truth & truth <= cb$upper__
    rb[r, ] <- cb$upper__ - cb$lower__
  }
}
el <- proc.time()[["elapsed"]] - t0
f3 <- function(v) paste(sprintf("%.3f", v), collapse = " ")
cat(sprintf("WALD reps %d covered %s of %s; mean width %s\n",
            sum(!is.na(cov_w[, 1])), paste(colSums(cov_w, na.rm = TRUE),
                                           collapse = " "),
            sum(!is.na(cov_w[, 1])), f3(colMeans(rw, na.rm = TRUE))))
cat(sprintf("BOOT reps %d covered %s of %s; mean width %s\n",
            sum(!is.na(cov_b[, 1])), paste(colSums(cov_b, na.rm = TRUE),
                                           collapse = " "),
            sum(!is.na(cov_b[, 1])), f3(colMeans(rb, na.rm = TRUE))))
cat(sprintf("elapsed %.0fs\n", el))
cat("done\n")
