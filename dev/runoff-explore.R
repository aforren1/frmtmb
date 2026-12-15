args <- commandArgs(TRUE)
arm <- if (length(args)) args[[1]] else "before"
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "frmtmb", format(packageVersion("frmtmb")),
    "RTMB", format(packageVersion("RTMB")), "brms",
    format(packageVersion("brms")), "lib:", find.package("frmtmb"), "\n")
options(width = 160)
rordbeta <- function(m, phi, xi, kappa) {
  n <- length(m)
  p0 <- plogis(xi - m)
  p1 <- 1 - plogis(xi + kappa - m)
  u <- runif(n)
  mu <- plogis(m)
  y <- rbeta(n, mu * phi, (1 - mu) * phi)
  y[u < p0] <- 0
  y[u > 1 - p1] <- 1
  y
}
quiet <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
  }, message = function(x) invokeRestart("muffleMessage"))
  attr(v, "w") <- w
  v
}
row <- function(tag, fit) {
  se <- sqrt(diag(vcov(fit, full = TRUE)))
  rs <- fit$cert$reasons
  pars <- unlist(lapply(rs, `[[`, "pars"))
  lost <- frmtmb:::sdr_of(fit)$se_lost
  cat(sprintf("%-28s level=%-5s reasons=%s\n   named=%s\n   se: %s\n   lost: %s\n",
              tag, fit$cert$level, paste(names(rs), collapse = ","),
              paste(pars, collapse = ","),
              paste(sprintf("%s=%.6g", names(se), se), collapse = " "),
              paste(sprintf("%s=%s", names(lost), lost), collapse = " ")))
}
set.seed(11)
n <- 300
x <- rnorm(n)
g <- factor(sample(letters[1:3], n, TRUE))
m <- 0.3 + 0.5 * x
for (s in 1:6) {
  set.seed(100 + s)
  d <- data.frame(x = x, g = g,
                  y = rordbeta(m, 6, -2, 9))
  cat("seed", 100 + s, "n0", sum(d$y == 0), "n1", sum(d$y == 1), "\n")
  if (sum(d$y == 1)) next
  row("no1 kappa~1", quiet(frm(y ~ x, data = d, family = ordbeta())))
  row("no1 kappa~g", quiet(frm(bf(y ~ x, kappa ~ g), data = d,
                                family = ordbeta())))
  row("no1 kappa~x", quiet(frm(bf(y ~ x, kappa ~ 1 + x), data = d,
                                family = ordbeta())))
  break
}
for (s in 1:6) {
  set.seed(200 + s)
  d <- data.frame(x = x, g = g, y = rordbeta(m, 6, -7, 9))
  cat("seed", 200 + s, "n0", sum(d$y == 0), "n1", sum(d$y == 1), "\n")
  if (sum(d$y == 0)) next
  row("no0", quiet(frm(y ~ x, data = d, family = ordbeta())))
  row("no0 xi~g", quiet(frm(bf(y ~ x, xi ~ g), data = d,
                             family = ordbeta())))
  break
}
for (s in 1:6) {
  set.seed(300 + s)
  d <- data.frame(x = x, g = g, y = rordbeta(m, 6, -7, 14))
  cat("seed", 300 + s, "n0", sum(d$y == 0), "n1", sum(d$y == 1), "\n")
  if (sum(d$y == 0) || sum(d$y == 1)) next
  row("no0 no1", quiet(frm(y ~ x, data = d, family = ordbeta())))
  break
}
# thres(): the release test's fixture and one drawn from the model
set.seed(3)
x <- rnorm(200)
d <- data.frame(y = cut(x + rnorm(200), c(-Inf, -0.5, 0.5, Inf),
                        labels = FALSE), x = x)
row("thres4 test", quiet(frm(y | thres(4) ~ x, data = d,
                              family = cumulative())))
row("thres5 test", quiet(frm(y | thres(5) ~ x, data = d,
                              family = cumulative())))
row("thres4 sratio", quiet(frm(y | thres(4) ~ x, data = d,
                                family = sratio())))
row("thres4 acat", quiet(frm(y | thres(4) ~ x, data = d,
                              family = acat())))
row("thres4 s2z", quiet(frm(y | thres(4) ~ x, data = d,
                             family = cumulative(threshold = "sum_to_zero"))))
