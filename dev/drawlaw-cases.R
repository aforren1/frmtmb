# Lane drawlaw: the random-slope fires of backlog 5478, rebuilt from their
# generators. Sourced from the worktree root, after frmtmb is attached.
#   dl_case(id) -> list(fit, d, mu, nd, oracle)
# fit: the frmtmb fit; d: its data; mu: the true conditional mean of each
# row; nd: one new-level row; oracle: list(mean, sd), the predictive law
# at nd with the parameters KNOWN (normal), or NULL.
# Ids: S0.1:<seed>, S0.2:<seed> (dev/predraw2-cases.R, 15 groups of 8);
# slpw:<seed>, slp10:<seed>, prsp:<seed>, ordrs:<seed>
# (dev/reviews/drawdir-review-survey.R).
local({
  ex <- parse("dev/reviews/drawdir-review-survey.R")
  keep <- vapply(ex, function(e) {
    is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("fq", "ilogit", "cum_mean", "cum_draw",
                                  "design", "seeds_of", "said_of")
  }, TRUE)
  for (e in ex[keep]) eval(e, globalenv())
})
source("dev/predraw2-cases.R")

dl_s_mu <- function(kind, seed) {
  sds <- as.numeric(substring(kind, 2))
  set.seed(2000 + seed)
  G <- 15
  m <- 8
  g <- rep(seq_len(G), each = m)
  x <- stats::rnorm(G * m)
  ug <- stats::rnorm(G, 0, 0.8)
  sg <- stats::rnorm(G, 0, sds)
  1 + 0.5 * x + ug[g] + sg[g] * x
}

dl_case <- function(id) {
  p <- strsplit(id, ":")[[1]]
  seed <- as.integer(p[2])
  if (p[1] %in% c("S0.1", "S0.2")) {
    cf <- case_fit(id)
    return(list(fit = cf$fit, d = model.frame(cf$fit),
                mu = dl_s_mu(p[1], seed), nd = cf$nd, oracle = cf$truth))
  }
  r <- design(p[1], seed)
  orc <- NULL
  if (p[1] %in% c("slpw", "slp10")) {
    ss <- if (p[1] == "slpw") 2 else 5.92
    S <- matrix(c(24.74^2, 0.066 * 24.74 * ss, 0.066 * 24.74 * ss, ss^2), 2)
    v <- c(1, 9)
    orc <- list(mean = 251.4 + 94.23, sd = sqrt(drop(v %*% S %*% v) +
                                                  25.59^2))
  }
  list(fit = r$fit, d = model.frame(r$fit), mu = r$mu, nd = r$nd,
       oracle = orc)
}

# coverage of the central 90% and 98% intervals of draws s under the
# oracle law, and their widths
dl_cover <- function(s, orc) {
  out <- character(0)
  for (a in c(0.1, 0.02)) {
    q <- stats::quantile(s, c(a / 2, 1 - a / 2), names = FALSE)
    cv <- if (is.null(orc)) NA_real_ else {
      stats::pnorm(q[2], orc$mean, orc$sd) - stats::pnorm(q[1], orc$mean,
                                                         orc$sd)
    }
    out <- c(out, sprintf("cov%02d %.3f w%02d %9.3f", round(100 * (1 - a)),
                          cv, round(100 * (1 - a)), q[2] - q[1]))
  }
  paste(out, collapse = " ")
}
