# Reviewer of lane gpjoint: fits without gp(), with one exact gp(), with
# an approximate gp() only, and refit() of them, on one arm. Saves every
# objective, estimate, code, warning and SE to an RDS for
# gpjoint-rv-same-cmp.R.
#   Rscript gpjoint-rv-same.R <arm base|lane> <out.rds>
args <- commandArgs(TRUE)
arm <- args[1]
libs <- switch(arm,
  base = "C:/Users/adf44/source/r/rellib-r27",
  lane = c("C:/Users/adf44/source/r/wt-gpjoint-lib",
           "C:/Users/adf44/source/r/rellib-r27"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
mkd <- function(seed, n = 80) {
  set.seed(33000 + seed)
  x <- sort(round(runif(n, 0, 10), 4))
  x2 <- round(runif(n, 0, 10), 4)
  z <- rnorm(n)
  w <- runif(n, 0.5, 1.5)
  g <- factor(sample(letters[1:8], n, TRUE))
  f <- if (seed %% 2) 2 * sin(3 * x) + 0.5 * x else 2 * (x > 5) - 1
  re <- rnorm(8, 0, 0.5)[g]
  data.frame(x = x, x2 = x2, z = z, w = w, g = g,
             yg = f + re + 0.3 * rnorm(n),
             ylow = f + 0.02 * exp(0.5 * z) * rnorm(n),
             yp = rpois(n, exp(f / 2 + re / 2 + 1)),
             yb = rbinom(n, 1, plogis(f)),
             ygam = rgamma(n, 20 * exp(0.3 * z), 20 * exp(0.3 * z) / exp(f / 2)),
             yw = f * w + 0.1 * rnorm(n))
}
specs <- list(
  nogp_re = list(bf(yg ~ x + (1 | g)), gaussian()),
  nogp_pois = list(bf(yp ~ x + (1 | g)), poisson()),
  nogp_sig = list(bf(yg ~ x, sigma ~ z), gaussian()),
  nogp_s = list(bf(yg ~ s(x)), gaussian()),
  hs_only = list(bf(ylow ~ gp(x, k = 10)), gaussian()),
  hs_sig = list(bf(ylow ~ gp(x, k = 10), sigma ~ z), gaussian()),
  hs_two = list(bf(yg ~ gp(x, k = 10) + gp(x2, k = 8)), gaussian()),
  gp1 = list(bf(ylow ~ gp(x)), gaussian()),
  gp1_pois = list(bf(yp ~ gp(x)), poisson()),
  gp1_re = list(bf(yg ~ gp(x) + (1 | g)), gaussian()),
  gp1_sig = list(bf(ylow ~ gp(x), sigma ~ z), gaussian()),
  gp1_gam = list(bf(ygam ~ gp(x), shape ~ z), Gamma(link = "log")),
  gp1_2d = list(bf(yg ~ gp(x, x2)), gaussian()),
  gp1_s = list(bf(yg ~ gp(x) + s(z)), gaussian()),
  gp1_byw = list(bf(yw ~ gp(x, by = w)), gaussian()),
  gp1_bern = list(bf(yb ~ gp(x)), bernoulli()))
grab <- function(expr) {
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(c) {
      w <<- c(w, paste0(class(c)[1], ": ", conditionMessage(c)))
      invokeRestart("muffleWarning")
    }, message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = w, el = proc.time()[[3]] - t0)
}
rec <- function(r) {
  f <- r$fit
  if (inherits(f, "error")) return(list(error = conditionMessage(f)))
  se <- tryCatch(sqrt(diag(vcov(f, full = TRUE))), error = function(e) NA)
  list(obj = f$opt$objective, par = f$opt$par, code = f$opt$convergence,
       ll = as.numeric(logLik(f)), warn = r$warn, se = se, el = r$el)
}
out <- list()
for (seed in 1:2) {
  d <- mkd(seed)
  for (nm in names(specs)) {
    sp <- specs[[nm]]
    key <- paste(nm, seed)
    r <- grab(frm(sp[[1]], data = d, family = sp[[2]]))
    out[[key]] <- rec(r)
    # refit() to a second response drawn from the fit, then with a start
    if (!inherits(r$fit, "error")) {
      set.seed(7 + seed)
      ys <- tryCatch(simulate(r$fit, nsim = 1)[[1]], error = function(e) NULL)
      if (!is.null(ys)) {
        out[[paste(key, "refit")]] <- rec(grab(refit(r$fit, ys)))
        out[[paste(key, "refit_start")]] <- rec(grab(
          refit(r$fit, ys, start = list(beta = r$fit$estimates$beta))))
      }
    }
    cat(sprintf("SAME %s | ll %.10f c%s | warn %d | refit %s | %.2f\n", key,
                out[[key]]$ll %||% NA, out[[key]]$code %||% "E",
                length(out[[key]]$warn),
                format(out[[paste(key, "refit")]]$ll %||% NA, digits = 12),
                out[[key]]$el %||% NA))
    flush.console()
  }
}
saveRDS(out, args[2])
cat("SAME DONE\n")
