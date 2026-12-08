# Review of lane routeb: designs that are not the lane's. Each fit on the
# year column against its standardized twin and lme4 (gaussian: lmer;
# poisson and binomial: glmer, Laplace).
# Usage: Rscript dev/routeb-review-probe.R <lib|r28> <designs> <seeds>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(lme4)
})
ns <- asNamespace("frmtmb")
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
cond <- function(expr) {
  w <- character(0)
  m <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, class(x)[1])
    invokeRestart("muffleWarning")
  }, message = function(x) {
    m <<- c(m, class(x)[1])
    invokeRestart("muffleMessage")
  })
  list(v = v, w = w, m = m)
}
gen <- function(des, seed) {
  set.seed(seed)
  ng <- 25
  per <- 12
  g <- factor(rep(seq_len(ng), each = per))
  n <- ng * per
  z <- stats::rnorm(n)
  b0 <- stats::rnorm(ng, 0, 0.6)
  h <- factor(sample(1:10, n, TRUE))
  bh <- stats::rnorm(10, 0, 0.5)
  f <- factor(rep(c("a", "b"), length.out = ng))[g]
  x <- 1990 + 5 * z
  out <- switch(des,
    neg = , negreml = data.frame(g = g, x = x,
      y = 1 + b0[g] - 0.7 * b0[g] * z + 0.2 * z + stats::rnorm(n)),
    beside = data.frame(g = g, h = h, x = x,
      y = 1 + b0[g] + 0.6 * b0[g] * z + bh[h] + stats::rnorm(n)),
    pois = data.frame(g = g, x = x,
      y = stats::rpois(n, exp(0.5 + 0.7 * b0[g] + 0.35 * b0[g] * z +
                                0.2 * z))),
    binom = data.frame(g = g, x = x, n = 20L,
      y = stats::rbinom(n, 20, stats::plogis(0.7 * b0[g] + 0.5 * b0[g] * z))),
    grby = data.frame(g = g, f = f, x = x,
      y = 1 + b0[g] + 0.5 * b0[g] * z + stats::rnorm(n)),
    sd0 = data.frame(g = g, x = x,
      y = 1 + b0[g] + 0.3 * z + stats::rnorm(n)),
    nearcor = data.frame(g = g, x = x,
      y = 1 + b0[g] + (0.5 * b0[g] + stats::rnorm(ng, 0, 0.06)[g]) * z +
        stats::rnorm(n)),
    stop("design"))
  out
}
form <- list(neg = y ~ x + (1 + x | g), negreml = y ~ x + (1 + x | g),
             beside = y ~ 1 + (1 + x | g) + (1 | h),
             pois = y ~ 1 + (1 + x | g),
             binom = y | trials(n) ~ 1 + (1 + x | g),
             grby = y ~ 1 + (1 + x | gr(g, by = f)),
             sd0 = y ~ x + (1 + x | g),
             nearcor = y ~ 1 + (1 + x | g))
fam <- list(pois = poisson(), binom = binomial())
lform <- list(neg = y ~ x + (1 + x | g), negreml = y ~ x + (1 + x | g),
              beside = y ~ 1 + (1 + x | g) + (1 | h),
              pois = y ~ 1 + (1 + x | g),
              binom = cbind(y, n - y) ~ 1 + (1 + x | g),
              sd0 = y ~ x + (1 + x | g),
              nearcor = y ~ 1 + (1 + x | g))
rel <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (!any(ok)) return(NA_real_)
  if (!all(is.finite(x) == is.finite(y))) return(Inf)
  max(abs(x[ok] - y[ok])) / max(abs(y[ok]))
}
for (des in strsplit(a[2], ",")[[1]]) for (seed in eval(parse(text = a[3]))) {
  d <- gen(des, seed)
  s <- sd(d$x)
  m <- mean(d$x)
  dz <- d
  dz$x <- (d$x - m) / s
  reml <- des == "negreml"
  fa <- fam[[des]] %||% gaussian()
  t0 <- proc.time()[["elapsed"]]
  f <- cond(frm(form[[des]], data = d, family = fa, REML = reml))
  t1 <- proc.time()[["elapsed"]] - t0
  z <- cond(frm(form[[des]], data = dz, family = fa, REML = reml))
  fv <- f$v
  zv <- z$v
  pp <- fv$opt$prefit_point
  route <- if (is.null(pp)) "none" else if (isTRUE(pp$boundary)) "BND" else
    "int"
  lme <- tryCatch({
    lf <- lform[[des]]
    if (is.null(lf)) NA_real_ else if (des %in% c("pois", "binom")) {
      as.numeric(logLik(suppressMessages(suppressWarnings(
        glmer(lf, data = dz, family = fa)))))
    } else {
      as.numeric(logLik(suppressMessages(suppressWarnings(
        lmer(lf, data = dz, REML = reml)))))
    }
  }, error = function(e) NA_real_)
  ll <- as.numeric(logLik(fv))
  lz <- as.numeric(logLik(zv))
  fe <- tryCatch(suppressWarnings(fitted(fv)[, "Est.Error"]),
                 error = function(e) NA)
  fz <- tryCatch(suppressWarnings(fitted(zv)[, "Est.Error"]),
                 error = function(e) NA)
  pe <- tryCatch(suppressWarnings(fitted(fv, re_formula = NA)[, "Est.Error"]),
                 error = function(e) NA)
  pz <- tryCatch(suppressWarnings(fitted(zv, re_formula = NA)[, "Est.Error"]),
                 error = function(e) NA)
  vsd <- function(v) {
    tryCatch({
      vc <- suppressWarnings(VarCorr(v))
      nm <- grep("^g", names(vc), value = TRUE)
      unlist(lapply(nm, function(k) vc[[k]]$sd["x", "Est.Error"]))
    }, error = function(e) NA_real_)
  }
  sx <- vsd(fv) * s
  sz <- vsd(zv)
  sgf <- tryCatch(suppressWarnings(VarCorr(fv))$residual__$sd[1, "Est.Error"],
                  error = function(e) NA_real_) %||% NA_real_
  sgz <- tryCatch(suppressWarnings(VarCorr(zv))$residual__$sd[1, "Est.Error"],
                  error = function(e) NA_real_) %||% NA_real_
  lost <- tryCatch(ns$sdr_of(fv)$se_lost, error = function(e) NULL)
  lzst <- tryCatch(ns$sdr_of(zv)$se_lost, error = function(e) NULL)
  gv <- tryCatch(ns$grad_verdict(fv), error = function(e) NULL)
  cat(sprintf(paste("%-8s seed %d route %-4s code %s | W [%s] M [%s] |",
                    "twin W [%s] M [%s] | lost [%s] twin [%s] |",
                    "ll %.9f twin %.9f lme4 %.9f | ll-twin %.2e ll-lme4 %.2e",
                    "log(s) %.4f | fittedSE %.2e popSE %.2e sdxSE %s sigSE",
                    "%.2e | gmax %s | t %.2f\n"),
              des, seed, route, fv$opt$convergence,
              paste(f$w, collapse = ","), paste(f$m, collapse = ","),
              paste(z$w, collapse = ","), paste(z$m, collapse = ","),
              paste(names(lost), lost, collapse = ","),
              paste(names(lzst), lzst, collapse = ","),
              ll, lz, lme, ll - lz, ll - lme, log(s),
              rel(fe, fz), rel(pe, pz),
              paste(sprintf("%.2e", sx / sz - 1), collapse = "/"),
              sgf / sgz - 1,
              format(gv$gmax %||% NA, digits = 3), t1))
}
cat("END\n")
