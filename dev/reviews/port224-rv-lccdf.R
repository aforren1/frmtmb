# Reviewer: row_lpdf_prob()'s right-censored row under trunc(ub = ) reads
# lccdf at av$trunc_ub raw (R/objective.R, the lSu line), not at the floored
# edge. A count family with cdf and lccdf but no cdf_log reaches it.
.libPaths(c("C:/Users/adf44/source/r/wt-port224-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(system.file(package = "frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "\n")
lam <- 3
mk <- function(name, with_lccdf) {
  args <- list(name, dpars = "mu", links = list(mu = "log"),
    type = "discrete", accepts_aterms = c("weights", "cens", "trunc"),
    lpdf = function(y, dpars, aterms) RTMB::dpois(y, dpars[["mu"]], log = TRUE),
    cdf = function(q, dpars, aterms) RTMB::ppois(q, dpars[["mu"]]),
    init_dpars = list(mu = function(y, aterms) mean(y)))
  if (with_lccdf) args$lccdf <- function(q, dpars, aterms) log1p(-RTMB::ppois(q, dpars[["mu"]]))
  do.call(frmtmb_family, args)
}
cat("RTMB::ppois(6.5, 3) =", format(RTMB::ppois(6.5, 3), digits = 12),
    " stats::ppois(6.5, 3) =", format(ppois(6.5, 3), digits = 12), "\n")
ref <- log(ppois(6, lam) - ppois(3, lam)) - log(ppois(6, lam))
cat(sprintf("reference right-censored at 3 inside trunc(ub = 6): %.10f\n", ref))
for (wl in c(FALSE, TRUE)) {
  fam <- mk(paste0("pc", wl), wl)
  for (ub in c(6, 6.5, 6.999999)) {
    v <- as.numeric(frmtmb::row_lpdf(fam, 3, 3, list(mu = lam),
                    list(cens = 1, trunc_ub = ub), NULL, exact = TRUE))
    cat(sprintf("lccdf slot %-5s ub %-9s right-censored row: %.10f\n", wl, format(ub), v))
  }
  # uncensored row under the same bound, for contrast
  v <- as.numeric(frmtmb::row_lpdf(fam, 3, 3, list(mu = lam),
                  list(trunc_ub = 6.5), NULL, exact = TRUE))
  cat(sprintf("lccdf slot %-5s ub 6.5 uncensored: %.10f  ref %.10f\n", wl, v,
              dpois(3, lam, log = TRUE) - log(ppois(6, lam))))
}
