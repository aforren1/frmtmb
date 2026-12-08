# Reviewer probe (port224): count trunc() bounds against brms 2.24.0's own
# R-side log_lik_<family>(), every count family, fractional and whole bounds.
# Arm: RV_ARM ("lane" or "base"), set by the wrapper script that sources this.
arm <- get0("RV_ARM", ifnotfound = "lane")
root <- "C:/Users/adf44/source/r/frmtmb-wt-port224"
libs <- c(if (arm == "lane") "C:/Users/adf44/source/r/wt-port224-lib",
          "C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
.libPaths(libs)
suppressMessages({library(frmtmb); library(brms)})
cat("arm:", arm, "lib:", dirname(system.file(package = "frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "brms", format(packageVersion("brms")), "\n")
out <- file.path(root, "dev/reviews/port224-rv-out", paste0("trunc-", arm, ".tsv"))

bprep <- function(fam, dp, Y, lb, ub, trials = NULL) {
  prep <- structure(list(ndraws = 1L, nobs = 1L), class = "brmsprep")
  prep$dpars <- lapply(dp, function(v) matrix(v, ncol = 1))
  prep$family <- fam
  prep$data <- list(Y = Y, lb = lb, ub = ub, trials = trials)
  prep
}
fams <- list(
  poisson = list(dp = list(mu = 3), b = NULL),
  negbinomial = list(dp = list(mu = 3, shape = 2), b = NULL),
  geometric = list(dp = list(mu = 3), b = NULL),
  binomial = list(dp = list(mu = 0.3), b = NULL, trials = 12),
  beta_binomial = list(dp = list(mu = 0.3, phi = 5), b = NULL,
                       trials = 12),
  discrete_weibull = list(dp = list(mu = 0.8, shape = 1.2),
                          b = NULL),
  com_poisson = list(dp = list(mu = 3, shape = 1.4),
                     b = NULL),
  hurdle_poisson = list(dp = list(mu = 3, hu = 0.2), b = NULL),
  hurdle_negbinomial = list(dp = list(mu = 3, shape = 2, hu = 0.2),
                            b = NULL),
  zero_inflated_poisson = list(dp = list(mu = 3, zi = 0.2),
                               b = NULL),
  zero_inflated_negbinomial = list(dp = list(mu = 3, shape = 2, zi = 0.2),
                                   b = NULL),
  zero_inflated_binomial = list(dp = list(mu = 0.3, zi = 0.2),
                                b = NULL, trials = 12),
  zero_inflated_beta_binomial = list(dp = list(mu = 0.3, phi = 5, zi = 0.2),
                                     b = NULL,
                                     trials = 12)
)
cases <- list(
  c(2, NA), c(2.5, NA), c(2.000001, NA), c(1.999999, NA), c(2.3, NA),
  c(NA, 6), c(NA, 6.5), c(NA, 6.000001), c(NA, 6.999999), c(NA, 6.7),
  c(2, 6), c(2.5, 6.5), c(1.999999, 6.999999), c(2.000001, 6.000001),
  c(3, 7), c(0.5, 6), c(-0.5, 6)
)
rows <- list()
for (nm in names(fams)) {
  f <- fams[[nm]]; f$b <- brms::brmsfamily(nm)
  fam <- tryCatch(frmtmb::brmsfamily(nm), error = function(e) NULL)
  if (is.null(fam)) { cat("no frmtmb family", nm, "\n"); next }
  cat(nm, "frmtmb dpars:", paste(fam$dpars, collapse = ","), "type", fam$type,
      "cdf_log", !is.null(fam$cdf_log), "\n")
  for (cs in cases) {
    lb <- if (is.na(cs[1])) NULL else cs[1]
    ub <- if (is.na(cs[2])) NULL else cs[2]
    for (y in 3:6) {
      av <- list(trunc_lb = lb, trunc_ub = ub)
      if (!is.null(f$trials)) av$trials <- f$trials
      fr <- tryCatch(as.numeric(frmtmb::row_lpdf(fam, y, y, f$dp, av, NULL,
                                                 exact = TRUE)),
                     error = function(e) NA_real_)
      br <- tryCatch(as.numeric(get(paste0("log_lik_", nm), asNamespace("brms"))(
        1, bprep(f$b, f$dp, y, lb, ub, f$trials))), error = function(e) NA_real_)
      # brms's documented meaning, whole-number support ceiling(lb):floor(ub)
      rows[[length(rows) + 1]] <- data.frame(
        family = nm, lb = if (is.null(lb)) NA else lb,
        ub = if (is.null(ub)) NA else ub, y = y,
        frmtmb = sprintf("%.17g", fr), brms = sprintf("%.17g", br))
    }
  }
}
res <- do.call(rbind, rows)
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
res$fr <- as.numeric(res$frmtmb); res$br <- as.numeric(res$brms)
res$rel <- abs(res$fr - res$br) / pmax(abs(res$br), 1e-300)
agg <- aggregate(rel ~ family, res, max, na.action = na.pass)
print(agg)
bad <- res[is.na(res$rel) | res$rel > 1e-9, c("family", "lb", "ub", "y", "fr", "br", "rel")]
cat("rows:", nrow(res), "rel > 1e-9 or NA:", nrow(bad), "\n")
print(bad, digits = 10)

# continuous families: lane must equal base bitwise; dump values
cont <- list(gaussian = list(mu = 0.3, sigma = 1.2), Gamma = NULL,
             lognormal = list(mu = 0.2, sigma = 0.7),
             exponential = list(mu = 2), weibull = list(mu = 2, shape = 1.5),
             student = list(mu = 0.3, sigma = 1.2, nu = 5))
cr <- list()
for (nm in names(cont)) {
  if (is.null(cont[[nm]])) next
  fam <- frmtmb::brmsfamily(nm)
  for (cs in list(c(0.5, 3.5), c(1.999999, NA), c(NA, 2.5), c(0.3, 2.7))) {
    lb <- if (is.na(cs[1])) NULL else cs[1]
    ub <- if (is.na(cs[2])) NULL else cs[2]
    for (y in c(1.1, 2.2)) {
      if (!is.null(lb) && nm %in% c("lognormal", "exponential", "weibull") && FALSE) next
      v <- tryCatch(as.numeric(frmtmb::row_lpdf(fam, y, y, cont[[nm]],
             list(trunc_lb = lb, trunc_ub = ub), NULL, exact = TRUE)),
             error = function(e) NA_real_)
      cr[[length(cr) + 1]] <- data.frame(family = nm, lb = if (is.null(lb)) NA else lb,
        ub = if (is.null(ub)) NA else ub, y = y, v = sprintf("%.17g", v))
    }
  }
}
write.table(do.call(rbind, cr),
            file.path(root, "dev/reviews/port224-rv-out", paste0("cont-", arm, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("done\n")
