# Review of the defect fixes, C: does the waiting standard-error check's
# analysis, run first, clear a truly flat direction? Two aliased group
# sds (g2 relabels g) beside eight covariates (12 outer parameters, so
# the check waits on its own), seeds 1 to 40, ML: the natural reading,
# whether SE first ran, the verdict at the fit and after the first
# standard-error use, and the objective along the alias.
#   Rscript dev/rel089-flatfix/review/probe14.R
.libPaths(c(Sys.getenv("PROBE_LIB", "C:/Users/adf44/source/r/rellib-r30"), "C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
`%||%` <- function(x, y) if (is.null(x)) y else x
alias_data <- function(seed, sdg) {
  set.seed(seed)
  n <- 300L
  d <- data.frame(g = factor(rep(1:30, length.out = n)))
  for (j in 1:8) d[[paste0("x", j)]] <- stats::rnorm(n)
  d$g2 <- factor(paste0("h", as.integer(d$g)))
  d$y <- 1 + 0.5 * d$x1 + stats::rnorm(30L, 0, sdg)[d$g] + stats::rnorm(n, 0, 0.5)
  d
}
fo <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + (1 | g) + (1 | g2)
cat("seed sdg evals waits_at_fit natural se_first flat ratio coords level_fit nwarn_fit level_after records_after lost_reasons split_dev\n")
for (sdg in c(0.7, 0.3)) for (seed in 1:40) {
  d <- alias_data(seed, sdg)
  w <- 0L
  fit <- withCallingHandlers(frm(fo, data = d), warning = function(x) { w <<- w + 1L; invokeRestart("muffleWarning") },
                             message = function(m) invokeRestart("muffleMessage"))
  fl <- fit$cert$evidence$flat
  # the natural reading with nothing the analysis names held
  H <- ns$cert_flat_hessian(fit$obj, fit$opt$par)$H
  nat <- ns$cert_flat_read(H)
  lvl <- fit$cert$level
  fc <- suppressWarnings(suppressMessages({ invisible(vcov(fit)); ns$fit_cert(fit) }))
  lost <- ns$sdr_of(fit)$se_lost
  p <- fit$opt$par; it <- which(names(p) == "theta")[1:2]
  T2 <- sum(exp(2 * p[it]))
  dv <- max(abs(vapply(c(0.1, 0.9), function(u) {
    q <- p; q[it[1]] <- 0.5 * log(u * T2); q[it[2]] <- 0.5 * log((1 - u) * T2)
    as.numeric(fit$obj$fn(q)) - fit$opt$objective
  }, 0)))
  cat(seed, sdg, fit$opt$evals %||% NA, !identical(fit$cert$evidence$se, "checked"),
      signif(nat$ratio, 3), fl$se_first, fl$flat, signif(fl$ratio, 3), fl$coords, lvl, w,
      fc$level, paste(names(fc$reasons), collapse = "+"),
      paste(names(lost), lost, sep = ":", collapse = ","), signif(dv, 2), "\n")
}
cat("PROBE14 DONE\n")
