# Reviewer of lane smallsilent, item 6062's other callers: the tape's
# log CDF and log survivor of families whose CDF helpers read ad_min()
# or ad_max(), at far q, against R's own distribution functions. The
# lane filed these callers as not audited (LOW).
#   Rscript smallsilent-rv-farcdf.R <lane|base>
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "lib", dirname(find.package("frmtmb")), "\n")
tape <- function(fam, slot, y, eta) {
  f <- function(p) {
    pars <- list()
    for (k in seq_along(eta)) {
      nm <- names(eta)[k]
      pars[[nm]] <- fam$links[[nm]]$linkinv(p[k])
      pars[[paste0(".eta_", nm)]] <- p[k]
    }
    fam[[slot]](y, pars, list())
  }
  out <- tryCatch({
    tp <- RTMB::MakeTape(f, unname(unlist(eta)))
    p0 <- unname(unlist(eta))
    c(v = tp(p0), gfin = all(is.finite(tp$jacobian(p0))))
  }, error = function(e) c(v = NA, gfin = NA))
  out
}
# each: family, linear predictors, reference log CDF and log survivor
cases <- list(
  gaussian = list(fam = gaussian(), eta = list(mu = 0, sigma = 0),
                  lcdf = function(q) pnorm(q, log.p = TRUE),
                  lccdf = function(q) pnorm(q, lower.tail = FALSE, log.p = TRUE),
                  qs = c(-1e300, -1e19, -1e17, -1e10, -40, 40, 1e10, 1e17, 1e19,
                         1e300)),
  student = list(fam = student(), eta = list(mu = 0, sigma = 0, nu = log(2)),
                 lcdf = function(q) pt(q, 3, log.p = TRUE),
                 lccdf = function(q) pt(q, 3, lower.tail = FALSE, log.p = TRUE),
                 qs = c(-1e300, -1e19, -1e17, -1e10, -40, 40, 1e10, 1e17, 1e19,
                        1e300)),
  lognormal = list(fam = lognormal(), eta = list(mu = 0, sigma = 0),
                   lcdf = function(q) plnorm(q, log.p = TRUE),
                   lccdf = function(q) plnorm(q, lower.tail = FALSE,
                                              log.p = TRUE),
                   qs = c(1e-300, 1e-17, 1e10, 1e17, 1e19, 1e300)),
  gamma = list(fam = Gamma(link = "log"), eta = list(mu = 0, shape = log(2)),
               lcdf = function(q) pgamma(q, 2, 2, log.p = TRUE),
               lccdf = function(q) pgamma(q, 2, 2, lower.tail = FALSE,
                                          log.p = TRUE),
               qs = c(1e-300, 1e-17, 30, 700, 1e10, 1e16, 1e17, 1e19, 1e300)),
  weibull = list(fam = weibull(), eta = list(mu = 0, shape = log(2)),
                 lcdf = function(q) pweibull(q, 2, 1 / gamma(1.5), log.p = TRUE),
                 lccdf = function(q) pweibull(q, 2, 1 / gamma(1.5),
                                              lower.tail = FALSE, log.p = TRUE),
                 qs = c(1e-300, 1e-17, 30, 1e10, 1e17, 1e19, 1e150)),
  exponential = list(fam = exponential(), eta = list(mu = 0),
                     lcdf = function(q) pexp(q, 1, log.p = TRUE),
                     lccdf = function(q) pexp(q, 1, lower.tail = FALSE,
                                              log.p = TRUE),
                     qs = c(1e-300, 1e-17, 30, 1e10, 1e17, 1e19, 1e300)),
  poisson = list(fam = poisson(), eta = list(mu = 0),
                 lcdf = function(q) ppois(q, 1, log.p = TRUE),
                 lccdf = function(q) ppois(q, 1, lower.tail = FALSE,
                                           log.p = TRUE),
                 qs = c(0, 30, 1e4, 1e10, 1e16, 1e17, 1e19)),
  negbinomial = list(fam = negbinomial(), eta = list(mu = 0, shape = 0),
                     lcdf = function(q) pnbinom(q, size = 1, mu = 1,
                                                log.p = TRUE),
                     lccdf = function(q) pnbinom(q, size = 1, mu = 1,
                                                 lower.tail = FALSE,
                                                 log.p = TRUE),
                     qs = c(0, 30, 1e4, 1e10, 1e16, 1e17, 1e19))
)
nbad <- 0L
for (nm in names(cases)) {
  cs <- cases[[nm]]
  for (q in cs$qs) {
    lc <- tape(cs$fam, "cdf", q, cs$eta)
    ls <- tape(cs$fam, "lccdf", q, cs$eta)
    rc <- cs$lcdf(q); rs <- cs$lccdf(q)
    lcv <- suppressWarnings(log(lc[["v"]]))
    off <- function(a, b) {
      if (is.na(a)) return(TRUE)
      if (is.infinite(b) || is.infinite(a)) return(!identical(a, b))
      abs(a - b) > 1e-8 * max(1, abs(b))
    }
    oc <- off(lcv, rc)
    if (!is.null(cs$fam$lccdf)) os <- off(ls[["v"]], rs) else os <- NA
    flag <- if (isTRUE(oc) || isTRUE(os)) "OFF" else "ok "
    if (flag == "OFF") nbad <- nbad + 1L
    cat(sprintf("%s %-11s q %-8.3g log cdf tape %-14.7g ref %-14.7g | lccdf tape %-14.7g ref %-14.7g grad finite %s %s\n",
                flag, nm, q, lcv, rc, ls[["v"]], rs, lc[["gfin"]],
                ls[["gfin"]]))
  }
}
cat("OFF rows", nbad, "\n")
cat("done\n")
