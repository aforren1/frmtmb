# Lane ordmix (round of 2026-11-30), backlog 5582 and 6118: an ordinal
# mixture with random effects whose fit-end standard-error check waits
# (se_check_at_fit()) and whose threshold standard error is above the
# cut. Data and designs of dev/ordstarts-run.R (mkg()), default fit only.
# Per seed: every warning at the fit, whether the check waited, every
# warning at the first summary(), then the threshold standard errors
# mixture_ord_thres_se() reads off the covariance summary() built.
#   Rscript dev/ordmix-r86-defer.R <arm> <family> <re> <n> <G> <seeds> <out>
#     arm: base (rellib-r23) | lane (wt-ordmix-lib first)
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
famname <- args[2]
re <- args[3]
nobs <- as.integer(args[4])
G <- as.integer(args[5])
seeds <- eval(parse(text = args[6]))
out <- args[7]
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), as.character(packageVersion("frmtmb")),
    "\n")
ns <- asNamespace("frmtmb")
src <- readLines("dev/optima-csmix.R")
eval(parse(text = src[grep("^mk <- ", src):(grep("^one <- ", src) - 1L)]))
mkg <- function(seed) {
  d <- mk(seed, n = nobs, mix = TRUE)
  set.seed(seed)
  x <- rnorm(nobs)
  z <- rnorm(nobs)
  cls <- rbinom(nobs, 1, 0.4)
  lat <- ifelse(cls == 1, 1.5 * x + 1, -0.8 * x - 1) + rlogis(nobs)
  stopifnot(identical(x, d$x), identical(z, d$z))
  g <- rep_len(seq_len(G), nobs)
  u0 <- rnorm(G, 0, 0.5)
  lat <- lat + u0[g]
  if (re %in% c("slope", "slopeu")) {
    u1 <- rnorm(G, 0, 0.3)
    lat <- lat + u1[g] * x
  }
  d$y <- 1L + (lat > -1 + 0.1 * z) + (lat > 0) + (lat > 1 - 0.1 * z)
  d$g <- factor(g)
  d
}
form <- switch(re,
  int = bf(y ~ x + z + (1 | g)),
  slope = bf(y ~ x + z + (1 + x | g)),
  slopeu = bf(y ~ x + z + (1 + x || g)))
fam <- function() {
  switch(famname,
    cum_cum = mixture(cumulative(), cumulative()),
    cum_sratio = mixture(cumulative(), sratio()))
}
clean <- function(s) substr(gsub("[\t\n\r]", " ", s), 1, 200)
catch <- function(expr) {
  w <- character()
  wc <- character()
  t0 <- proc.time()[["elapsed"]]
  v <- tryCatch(withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    wc <<- c(wc, class(x)[1])
    invokeRestart("muffleWarning")
  }, message = function(x) invokeRestart("muffleMessage")),
  error = function(e) e)
  list(v = v, w = w, wc = wc, el = proc.time()[["elapsed"]] - t0)
}
first <- !file.exists(out)
for (s in seeds) {
  d <- mkg(s)
  r <- catch(frm(form, family = fam(), data = d))
  f <- r$v
  row <- data.frame(arm = arm, family = famname, re = re, n = nobs, G = G,
                    seed = s, el_fit = r$el)
  if (inherits(f, "error")) {
    row$err <- clean(conditionMessage(f))
  } else {
    resp <- names(f$spec$responses)[1]
    row$err <- ""
    row$ll <- as.numeric(logLik(f))
    row$code <- f$opt$convergence
    row$deferred <- !is.null(f$cache$se_deferred)
    row$fit_nwarn <- length(r$w)
    row$fit_unplaced <- any(grepl("do not place", r$w))
    row$fit_degen <- any(grepl("degenerate boundary", r$w))
    row$fit_wc <- paste(unique(r$wc), collapse = ",")
    row$fit_w <- paste(clean(r$w), collapse = " | ")
    sm <- catch(summary(f))
    row$el_sum <- sm$el
    row$sum_nwarn <- length(sm$w)
    row$sum_unplaced <- any(grepl("do not place", sm$w))
    row$sum_degen <- any(grepl("degenerate boundary", sm$w))
    row$sum_wc <- paste(unique(sm$wc), collapse = ",")
    row$sum_w <- paste(clean(sm$w), collapse = " | ")
    se <- tryCatch(suppressWarnings(ns$mixture_ord_thres_se(f, resp)),
                   error = function(e) c(NA, NA))
    row$tse1 <- se[1]
    row$tse2 <- se[2]
    row$any_warn <- row$fit_nwarn + row$sum_nwarn > 0
  }
  cols <- c("arm", "family", "re", "n", "G", "seed", "el_fit", "ll", "code",
            "deferred", "tse1", "tse2", "fit_nwarn", "fit_unplaced",
            "fit_degen", "sum_nwarn", "sum_unplaced", "sum_degen",
            "any_warn", "el_sum", "fit_wc", "sum_wc", "err", "fit_w",
            "sum_w")
  for (cn in setdiff(cols, names(row))) row[[cn]] <- NA
  row <- row[cols]
  utils::write.table(row, out, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = first, append = !first)
  first <- FALSE
  cat(sprintf("%s %s %s n%d seed %d ll %.4f code %s def %s tse %.4g %.4g fitw %s sumw %s\n",
              arm, famname, re, nobs, s, row$ll, row$code, row$deferred,
              row$tse1, row$tse2, row$fit_nwarn, row$sum_nwarn))
}
cat("DONE\n")
