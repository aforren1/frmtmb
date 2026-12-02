# Review of lane drawlaw (option (c)): brms 2.23.0 (default priors) on
# warn-only fires the lane did not measure, against frmtmb's lane law and
# the 0.84.0 law (the verdict's fire set FALSE), 20000 draws each.
# brms: 4 chains, 6000 iterations after 1000 warmup, seed 11; new level
# from posterior_predict(allow_new_levels = TRUE, sample_new_levels =
# "gaussian"), seed 1. frmtmb: predict(), seed 1.
# Usage: Rscript drawlaw-rv-brms.R <lib> <id> [...]   (ids S0.1:<s>,
# S0.2:<s>, pslope:<s>, bslope:<s>, slpw:<s>)
args <- commandArgs(TRUE)
.libPaths(c(args[1], "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
setwd("C:/Users/adf44/source/r/frmtmb-wt-drawlaw")
cat("lib:", dirname(find.package("frmtmb")), "brms",
    format(packageVersion("brms")), "\n")
source("dev/drawlaw-cases.R")
q <- function(expr) suppressMessages(suppressWarnings(expr))
ilg <- function(x) 1 / (1 + exp(-x))
ndr <- 20000L
glmm_case <- function(kind, seed) {
  set.seed(3000 + seed)
  G <- 15; m <- 8
  d <- data.frame(g = factor(rep(seq_len(G), each = m)),
                  x = stats::rnorm(G * m), N = 10L)
  u <- stats::rnorm(G, 0, 0.5)
  s <- stats::rnorm(G, 0, 0.1)
  if (kind == "pslope") {
    eta <- 1 + 0.3 * d$x + u[d$g] + s[d$g] * d$x
    d$y <- stats::rpois(nrow(d), exp(eta))
    fit <- q(frm(bf(y ~ x + (1 + x | g)), family = poisson(), data = d))
  } else {
    eta <- 0 + 0.5 * d$x + u[d$g] + s[d$g] * d$x
    d$y <- stats::rbinom(nrow(d), 10, ilg(eta))
    fit <- q(frm(bf(y | trials(N) ~ x + (1 + x | g)), family = binomial(),
                 data = d))
  }
  list(fit = fit, d = d, eta = eta,
       nd = data.frame(x = 2, g = factor("new"), N = 10L))
}
wq <- function(s) {
  qq <- function(a) diff(stats::quantile(s, c(a / 2, 1 - a / 2), names = FALSE,
                                         type = 1))
  c(w90 = qq(0.1), w98 = qq(0.02))
}
compiled <- list()
for (id in args[-1]) {
  kind <- strsplit(id, ":")[[1]][1]
  seed <- as.integer(strsplit(id, ":")[[1]][2])
  cs <- if (kind %in% c("pslope", "bslope")) glmm_case(kind, seed) else
    q(dl_case(id))
  fit <- cs$fit
  set.seed(1)
  pl <- q(predict(fit, newdata = cs$nd, allow_new_levels = TRUE, ndraws = ndr,
                  summary = FALSE))[, 1]
  chk <- fit$cache[["draw_check"]]
  dl <- fit$cache[["draw_dir_law"]]
  c0 <- chk
  c0$fire <- FALSE
  assign("draw_check", c0, envir = fit$cache)
  set.seed(1)
  pn <- q(predict(fit, newdata = cs$nd, allow_new_levels = TRUE, ndraws = ndr,
                  summary = FALSE))[, 1]
  fo <- switch(kind,
    S0.1 = , S0.2 = , pslope = brms::bf(y ~ x + (1 + x | g)),
    bslope = brms::bf(y | trials(N) ~ x + (1 + x | g)),
    slpw = brms::bf(Reaction ~ Days + (Days | Subject)))
  fam <- switch(kind, pslope = brms::brmsfamily("poisson"),
                bslope = brms::brmsfamily("binomial"),
                brms::brmsfamily("gaussian"))
  t0 <- proc.time()[[3]]
  b <- q(if (is.null(compiled[[kind]])) {
    brms::brm(fo, family = fam, data = cs$d, chains = 4, iter = 6000,
              warmup = 1000, seed = 11, refresh = 0, cores = 1)
  } else {
    update(compiled[[kind]], newdata = cs$d, chains = 4, iter = 6000,
           warmup = 1000, seed = 11, refresh = 0, cores = 1,
           recompile = FALSE)
  })
  if (is.null(compiled[[kind]])) compiled[[kind]] <- b
  rh <- max(brms::rhat(b), na.rm = TRUE)
  ndiv <- sum(subset(brms::nuts_params(b), Parameter == "divergent__")$Value)
  set.seed(1)
  pb <- brms::posterior_predict(b, newdata = cs$nd, allow_new_levels = TRUE,
                                sample_new_levels = "gaussian")[, 1]
  wl <- wq(pl); wn <- wq(pn); wb <- wq(pb)
  cat(sprintf("== %s wo %s maps %s | brms %.0f s rhat %.4f div %d w90 %.3f w98 %.3f | lane w90 %.3f (%.3f) w98 %.3f (%.3f) | norm w90 %.3f (%.3f) w98 %.3f (%.3f)\n",
              id, isTRUE(chk$warn_only), if (is.list(dl)) length(dl) else "-",
              proc.time()[[3]] - t0, rh, ndiv, wb[1], wb[2],
              wl[1], wl[1] / wb[1], wl[2], wl[2] / wb[2],
              wn[1], wn[1] / wb[1], wn[2], wn[2] / wb[2]))
}
cat("DONE\n")
