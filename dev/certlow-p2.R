# Lane certlow item 2: vcov()'s ordinal-threshold block (fixef rows read
# through brms_fixef_extra_vcov()) and the rows a flat verdict names.
# (a) a cumulative fit with two grouping factors that are one factor
#     under two labels (only the sum of their variances enters): the flat
#     test names the two sds and nothing else, exactly;
# (b) a cumulative fit of the nonlinear ridge c0 + exp(a)^k with a ~ (1 |
#     g), curved only by a weak prior on k: the flat directions move a, k
#     and the group sd, and carry small loadings on the rest.
# Per fit: the level, the flat verdict's names, the NaN rows of vcov(),
# and the largest unnamed loading of the flat directions.
# Usage: Rscript dev/certlow-p2.R <before|after> [ndraw]
source("dev/certlow-head.R")
a <- commandArgs(trailingOnly = TRUE)
ndraw <- if (length(a) >= 2) as.integer(a[[2]]) else 5L

alias_ord <- function(seed, k) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::rnorm(n),
                  g = factor(rep(seq_len(ng), length.out = n)))
  d$g2 <- factor(paste0("h", d$g))
  lat <- 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$g] + stats::rlogis(n)
  d$y <- as.integer(cut(lat, c(-Inf, -1, 0, 1, Inf)))
  d$x <- d$x * (1 + 2e-15 * k)
  d
}
ridge_ord <- function(seed, k) {
  set.seed(seed)
  d <- data.frame(g = factor(rep(seq_len(8), each = 25)))
  d$x <- stats::rnorm(nrow(d))
  u <- stats::rnorm(8, 0, 0.6)[d$g]
  lat <- 0.3 * d$x + exp(0.3 + u)^0.8 + stats::rlogis(nrow(d), 0, 0.3)
  d$y <- as.integer(cut(lat, stats::quantile(lat, c(0, 0.25, 0.5, 0.75, 1)),
                        include.lowest = TRUE))
  d$x <- d$x * (1 + 2e-15 * k)
  d
}
tot <- 0L
bad <- 0L
report <- function(fit, label) {
  fl <- fit$cert$evidence$flat
  V <- suppressWarnings(vcov(fit))
  se <- sqrt(diag(V))
  nanr <- names(se)[!is.finite(se)]
  N <- attr(fl$pars, "null")
  Hs <- attr(fl$pars, "hess")
  on <- ns$outer_par_names(fit)
  unl <- NA
  if (is.matrix(N) && is.matrix(Hs)) {
    D <- sqrt(abs(diag(Hs)))
    Q <- qr.Q(qr(N * D))
    ld <- sqrt(rowSums(Q^2))
    unl <- max(ld[!on %in% attr(fl$pars, "outer")])
  }
  lost <- ns$sdr_of(fit)$se_lost
  tot <<- tot + 1L
  cat(sprintf("%-14s level %-12s flat %s [%s] lost [%s] | vcov NaN rows: %s | max unnamed loading %.3g\n",
              label, fit$cert$level, isTRUE(fl$flat),
              paste(fl$pars, collapse = ","),
              paste(names(lost), collapse = ","),
              if (length(nanr)) paste(nanr, collapse = ",") else "none",
              unl))
  invisible(nanr)
}
for (seed in 1) {
  for (k in seq_len(ndraw) - 1L) {
    fit <- suppressWarnings(suppressMessages(
      frm(y ~ x + (1 | g) + (1 | g2), data = alias_ord(seed, k),
          family = cumulative())))
    report(fit, paste("alias", seed, k))
  }
}
form <- bf(y ~ c0 + exp(a)^k, c0 ~ 0 + x, a ~ 1 + (1 | g), k ~ 1, nl = TRUE)
pr <- set_prior("normal(0.5, 1000)", nlpar = "k")
for (seed in c(77, 81)) {
  for (k in seq_len(ndraw) - 1L) {
    fit <- tryCatch(suppressWarnings(suppressMessages(
      frm(form, data = ridge_ord(seed, k), family = cumulative(),
          prior = pr))), error = function(e) {
            cat("ridge", seed, k, "error:", conditionMessage(e), "\n")
            NULL
          })
    if (!is.null(fit)) report(fit, paste("ridge", seed, k))
  }
}
cat("fits", tot, "\n")
cat("P2 DONE\n")
