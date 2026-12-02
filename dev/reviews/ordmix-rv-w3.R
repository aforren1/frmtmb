# Review of lane ordmix (round of 2026-11-30), backlog 5653: the per-unit
# objective scale. Part U: fits without weights (and with weights all 1),
# compared identical() across arms. Part W: weighted fits at constant
# scales c of one weight pattern, per arm: the per-unit logLik, the
# convergence code, every warning, the polish record, the lost SEs.
#   Rscript dev/reviews/ordmix-rv-w3.R <arm> W <out.rds> <scales>
# (each weight pattern divided by the mean of its positive weights first,
# so that scale s is the mean weight opt_fn_scale() reads)
# (fix round 1 check: scales given, plus an extension family, royston_parmar)
#     arm: base (rellib-r23) | lane (wt-ordmix-lib first); part U | W
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
part <- args[2]
out <- args[3]
only <- NULL
scales <- as.numeric(strsplit(args[4], ",")[[1]])
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages({library(frmtmb); library(frmtmb.survival)})
cat("lib:", find.package("frmtmb"), as.character(packageVersion("frmtmb")),
    "\n")
clean <- function(s) substr(gsub("[\t\n\r]", " ", s), 1, 160)
run <- function(expr) {
  w <- character()
  m <- character()
  t0 <- proc.time()[["elapsed"]]
  f <- tryCatch(withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, paste0("[", class(c)[1], "] ", clean(conditionMessage(c))))
    invokeRestart("muffleWarning")
  }, message = function(c) {
    m <<- c(m, clean(conditionMessage(c)))
    invokeRestart("muffleMessage")
  }), error = function(e) e)
  el <- proc.time()[["elapsed"]] - t0
  if (inherits(f, "error")) {
    return(list(err = clean(conditionMessage(f)), w = w, el = el))
  }
  ws <- character()
  fx <- withCallingHandlers(tryCatch(fixef(f), error = function(e) NULL),
    warning = function(c) {
      ws <<- c(ws, paste0("[", class(c)[1], "] ", clean(conditionMessage(c))))
      invokeRestart("muffleWarning")
    })
  se <- if (is.null(fx)) NA else fx[, "Est.Error"]
  list(err = NULL, w = w, m = m, ws = ws, el = el,
       ll = as.numeric(logLik(f)), obj = f$opt$objective,
       fnv = as.numeric(f$obj$fn(f$opt$par)),
       code = f$opt$convergence, msg = f$opt$message,
       par = f$opt$par, evals = f$opt$evals, polish = f$opt$polish,
       restart = !is.null(f$opt$restart), se = se,
       nlost = sum(!is.finite(se)),
       grad = tryCatch(max(abs(f$obj$gr(f$opt$par))), error = function(e) NA),
       vc = tryCatch(suppressWarnings(as.matrix(vcov(f))),
                     error = function(e) NULL))
}
mkd <- function(seed, n = 600, G = 30) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), g = factor(rep_len(seq_len(G), n)))
  u <- rnorm(G, 0, 0.6)[d$g]
  d$yg <- 1 + 0.5 * d$x + u + rnorm(n)
  d$yp <- rpois(n, exp(0.3 + 0.4 * d$x + u))
  d$yb <- rbinom(n, 1, plogis(-0.2 + 0.8 * d$x + u))
  d$yo <- cut(0.9 * d$x + u + rlogis(n), c(-Inf, -1, 0.3, 1.5, Inf),
              labels = FALSE)
  d$ygam <- rgamma(n, shape = 3, rate = 3 / exp(0.2 + 0.3 * d$x))
  d$ynb <- rnbinom(n, mu = exp(1 + 0.4 * d$x), size = 2)
  d$x1 <- runif(n, 1, 2)
  d$ypoly <- sin(3 * d$x1) + rnorm(n, 0, 0.2)
  cls <- rbinom(n, 1, 0.4)
  d$ymix <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + rnorm(n)
  tt <- rweibull(n, 1.5, exp(0.5 - 0.4 * d$x))
  cc <- rexp(n, 0.3)
  d$tsv <- pmin(tt, cc)
  d$cens <- as.integer(tt > cc)
  d
}
pr_b <- set_prior("normal(0, 0.1)", class = "b")
# name = list(lhs, rhs, extra frm() arguments)
cases <- list(
  gau = list("yg", "x", list()),
  pois_re = list("yp", "x + (1 | g)", list(family = poisson())),
  bin_re = list("yb", "x + (1 | g)", list(family = bernoulli())),
  reml = list("yg", "x + (1 | g)", list(REML = TRUE)),
  quad = list("yb", "x + (1 | g)", list(family = bernoulli(),
                                        quadrature = TRUE)),
  imp = list("yp", "x + (1 | g)", list(family = poisson(),
                                       importance = 50L)),
  prior = list("yg", "x", list(prior = pr_b)),
  poly6 = list("ypoly", "poly(x1, 6, raw = TRUE)", list()),
  cum_re = list("yo", "x + (1 | g)", list(family = cumulative())),
  gamma = list("ygam", "x", list(family = Gamma("log"))),
  negbin = list("ynb", "x", list(family = negbinomial())),
  mixgau = list("ymix", "x", list(family = mixture(gaussian(), gaussian()))),
  rp = list("ysv", "x", list(family = frmtmb.survival::royston_parmar(df = 2)))
)
if (!is.null(only)) cases <- cases[only]
fitc <- function(cs, d, weighted) {
  lhs <- if (cs[[1]] == "ysv") {
    if (weighted) "tsv | cens(cens) + weights(w)" else "tsv | cens(cens)"
  } else if (weighted) paste(cs[[1]], "| weights(w)") else cs[[1]]
  fo <- stats::as.formula(paste(lhs, "~", cs[[2]]))
  do.call(frm, c(list(bf(fo), data = d), cs[[3]]))
}
# weight patterns: continuous, integer frequencies with zeros, many zeros
pat <- function(d, kind, seed) {
  set.seed(seed + 1000)
  n <- nrow(d)
  switch(kind,
    cont = runif(n, 0.2, 3),
    freq = rpois(n, 2),
    zeros = ifelse(runif(n) < 0.5, 0, runif(n, 0.5, 2)))
}
res <- list()
if (part == "U") {
  for (seed in 1:3) {
    d <- mkd(seed)
    d$w <- 1
    for (nm in names(cases)) {
      res[[paste("U", nm, seed, "now")]] <- run(fitc(cases[[nm]], d, FALSE))
      res[[paste("U", nm, seed, "w1")]] <- run(fitc(cases[[nm]], d, TRUE))
      cat("U", nm, seed, "\n")
    }
  }
} else {

  for (seed in 1:3) {
    d <- mkd(seed)
    for (kind in c("cont", "freq", "zeros")) {
      w0 <- pat(d, kind, seed)
      w0 <- w0 / mean(w0[w0 > 0])
      for (nm in names(cases)) {
        for (s in scales) {
          d$w <- w0 * s
          r <- run(fitc(cases[[nm]], d, TRUE))
          r$scale <- s
          res[[paste("W", nm, kind, seed, s)]] <- r
          cat("W", nm, kind, seed, s, if (!is.null(r$err)) r$err else
            sprintf("ll/s %.8f code %d nw %d nlost %d", r$ll / s, r$code,
                    length(r$w), r$nlost), "\n")
        }
      }
    }
  }
}
saveRDS(res, out)
cat("ORDMIX-RV part", part, arm, "done", format(Sys.time()), "\n")
