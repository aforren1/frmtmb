# Whole-fit cost of Beta() and of zero_one_inflated_beta(): frm() at n
# rows, minimum elapsed over 5 fits, with a fixed arithmetic control in
# the same process to show the machine's load. Seed 20261205.
#   Rscript dev/parity4-fitcost.R base|<lib> [n ...]
args <- commandArgs(TRUE)
lib <- if (length(args) && args[1] != "base") args[1] else NULL
ns_ <- if (length(args) > 1) as.integer(args[-1]) else c(1000L, 10000L)
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
ctl <- function() { s <- 0; for (i in 1:3e6) s <- s + sqrt(i); s }
tmin <- function(expr, k = 5) {
  e <- substitute(expr)
  min(vapply(seq_len(k), function(i) {
    t0 <- proc.time()[["elapsed"]]
    eval(e, parent.frame(3))
    proc.time()[["elapsed"]] - t0
  }, 0))
}
for (n in ns_) {
  set.seed(20261205)
  x <- stats::rnorm(n)
  g <- factor(sample(20, n, TRUE))
  mu <- stats::plogis(0.3 + 0.5 * x + stats::rnorm(20, 0, 0.3)[g])
  y <- stats::rbeta(n, mu * 50, (1 - mu) * 50)
  d <- data.frame(y = y, x = x, g = g)
  d$yz <- ifelse(stats::runif(n) < 0.1, stats::rbinom(n, 1, 0.5), d$y)
  t_ctl <- tmin(ctl())
  t_b <- tmin(frm(bf(y ~ x), family = Beta(), data = d))
  t_bre <- tmin(frm(bf(y ~ x + (1 | g)), family = Beta(), data = d), k = 3)
  t_z <- tmin(frm(bf(yz ~ x), family = zero_one_inflated_beta(), data = d))
  f <- frm(bf(y ~ x + (1 | g)), family = Beta(), data = d)
  cat(sprintf(paste0("n %d: control %.2f s; Beta %.2f s; Beta + (1|g) %.2f s; ",
                     "zoib %.2f s; logLik(Beta + re) %.10f\n"),
              n, t_ctl, t_b, t_bre, t_z, as.numeric(logLik(f))))
}
cat("DONE\n")
