# Review of lane drawlaw (option (c), backlog 5478): coverage over
# simulated data sets with the parameters known. Per seed: fit, then
# predict() a new level (4000 draws, seed 1) and, where the per-direction
# check fires warn-only, the same with the verdict's fire set FALSE (the
# 0.84.0 law: normal law plus side law). On warn-only fires also the
# in-sample 90%/98% coverage per row under the true conditional law.
# Usage: Rscript drawlaw-rv-cov.R <lib|base> <design> <from> <to>
# Designs: S0.1, S0.2, slpw (lane generators), pslope, bslope (below).
args <- commandArgs(TRUE)
lib <- args[1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
setwd("C:/Users/adf44/source/r/frmtmb-wt-drawlaw")
cat("lib:", dirname(find.package("frmtmb")), "\n")
source("dev/drawlaw-cases.R")
kind <- args[2]
seeds <- as.integer(args[3]):as.integer(args[4])
ndr <- 4000L
q <- function(expr) suppressMessages(suppressWarnings(expr))
ilg <- function(x) 1 / (1 + exp(-x))

# poisson / binomial(10) random slope, slope sd 0.1, 15 groups of 8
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
    return(list(fit = fit, eta = eta, nd = data.frame(x = 2, g = factor("new"),
                                                      N = 10L)))
  }
  eta <- 0 + 0.5 * d$x + u[d$g] + s[d$g] * d$x
  d$y <- stats::rbinom(nrow(d), 10, ilg(eta))
  fit <- q(frm(bf(y | trials(N) ~ x + (1 + x | g)), family = binomial(),
               data = d))
  list(fit = fit, eta = eta, nd = data.frame(x = 2, g = factor("new"),
                                             N = 10L))
}
# the new level's true predictive pmf at x = 2 (0:400)
orc_pmf <- if (kind %in% c("pslope", "bslope")) local({
  set.seed(99)
  e <- (if (kind == "pslope") 1 + 0.6 else 1) + stats::rnorm(4e5, 0, 0.5) +
    2 * stats::rnorm(4e5, 0, 0.1)
  yy <- 0:400
  if (kind == "pslope") {
    rowMeans(sapply(exp(e[1:20000]), function(l) stats::dpois(yy, l)))
  } else {
    rowMeans(sapply(ilg(e[1:20000]), function(p) stats::dbinom(yy, 10, p)))
  }
})
cov_disc <- function(s, pmf) {
  out <- character(0)
  for (a in c(0.1, 0.02)) {
    qq <- stats::quantile(s, c(a / 2, 1 - a / 2), names = FALSE, type = 1)
    cv <- sum(pmf[(qq[1]:qq[2]) + 1])
    out <- c(out, sprintf("cov%02d %.3f w%02d %9.3f", round(100 * (1 - a)),
                          cv, round(100 * (1 - a)), qq[2] - qq[1]))
  }
  paste(out, collapse = " ")
}
# in-sample: mean over rows of P(lo_i <= y_i* <= hi_i) under the true law
ins_cov <- function(P, cs) {
  r <- character(0)
  for (a in c(0.1, 0.02)) {
    lo <- apply(P, 2, stats::quantile, a / 2, names = FALSE, type = 1)
    hi <- apply(P, 2, stats::quantile, 1 - a / 2, names = FALSE, type = 1)
    cv <- if (kind %in% c("S0.1", "S0.2")) {
      stats::pnorm(hi, cs$mu, 1) - stats::pnorm(lo, cs$mu, 1)
    } else if (kind == "slpw") {
      stats::pnorm(hi, cs$mu, 25.59) - stats::pnorm(lo, cs$mu, 25.59)
    } else if (kind == "pslope") {
      l <- exp(cs$eta)
      stats::ppois(hi, l) - stats::ppois(lo - 1, l)
    } else {
      p <- ilg(cs$eta)
      stats::pbinom(hi, 10, p) - stats::pbinom(lo - 1, 10, p)
    }
    r <- c(r, sprintf("in%02d %.4f", round(100 * (1 - a)), mean(cv)))
  }
  paste(r, collapse = " ")
}
classes <- function(expr) {
  said <- character(0)
  val <- withCallingHandlers(expr,
    warning = function(w) {
      said <<- c(said, class(w)[1]); invokeRestart("muffleWarning")
    }, message = function(m) {
      said <<- c(said, class(m)[1]); invokeRestart("muffleMessage")
    })
  list(val = val, said = paste(unique(said), collapse = ","))
}
for (seed in seeds) {
  id <- paste0(kind, ":", seed)
  t0 <- proc.time()[[3]]
  cs <- tryCatch(if (kind %in% c("pslope", "bslope")) glmm_case(kind, seed)
                 else q(dl_case(id)), error = function(e) NULL)
  if (is.null(cs) || is.null(cs$fit)) { cat("==", id, "fit failed\n"); next }
  fit <- cs$fit
  cover <- function(s) if (is.null(cs$oracle)) cov_disc(s, orc_pmf) else
    dl_cover(s, cs$oracle)
  set.seed(1)
  p1 <- classes(predict(fit, newdata = cs$nd, allow_new_levels = TRUE,
                        ndraws = ndr, summary = FALSE))
  chk <- fit$cache[["draw_check"]]
  dl <- fit$cache[["draw_dir_law"]]
  line <- sprintf("== %s fire %s wo %s dir %s maps %s ends %s | lane %s | said %s",
                  id, isTRUE(chk$fire), isTRUE(chk$warn_only),
                  format(chk$dir, digits = 4),
                  if (is.list(dl)) length(dl) else "-",
                  if (NROW(chk$ends)) paste(sprintf("%d%+d:%.2f", chk$ends$pos,
                    chk$ends$side, chk$ends$stat), collapse = ";") else "-",
                  cover(p1$val[, 1]), p1$said)
  if (isTRUE(chk$fire) && isTRUE(chk$warn_only)) {
    set.seed(1)
    pin1 <- q(predict(fit, ndraws = ndr, summary = FALSE))
    c0 <- chk
    c0$fire <- FALSE
    assign("draw_check", c0, envir = fit$cache)
    set.seed(1)
    p0 <- q(predict(fit, newdata = cs$nd, allow_new_levels = TRUE,
                    ndraws = ndr, summary = FALSE))[, 1]
    set.seed(1)
    pin0 <- q(predict(fit, ndraws = ndr, summary = FALSE))
    line <- paste0(line, " | norm ", cover(p0), " | ins lane ",
                   ins_cov(pin1, cs), " norm ", ins_cov(pin0, cs))
  }
  cat(line, sprintf("| %.0f s\n", proc.time()[[3]] - t0))
}
cat("DONE\n")
