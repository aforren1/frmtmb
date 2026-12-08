# Lane seremeas: the cumulative REML fits of x..x^5 with (1 | g) of
# dev/seremeas-cum5.R over ulp draws of the covariate (x * (1 + 2e-15 k)):
# what each loses, whether predict() draws, whether fitted() warns.
#   Rscript dev/seremeas-probe2.R <base|lane> <readers|routes> <seed> <ks>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
case <- a[2]
seed <- as.integer(a[3])
ks <- eval(parse(text = a[4]))
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "arm", arm, "case", case, "seed", seed, "\n")
data_of <- function(seed, k) {
  set.seed(seed)
  if (case == "readers") {
    d <- data.frame(x = stats::runif(300, 1, 2),
                    g = factor(rep(1:30, length.out = 300)),
                    f = factor(rep(c("a", "b"), length.out = 300)))
    eta <- sin(3 * d$x) + stats::rnorm(30, 0, 0.5)[d$g] + 0.3 * (d$f == "b")
    invisible(stats::rnorm(300, 0, 0.3))
    d$yc <- factor(cut(0.8 * eta + stats::rlogis(300), c(-Inf, 0, 0.8, Inf),
                       labels = c("lo", "mid", "hi")), ordered = TRUE)
  } else {
    d <- data.frame(x = stats::runif(300, 1, 2),
                    g = factor(rep(seq_len(30), length.out = 300)))
    z <- stats::rlogis(300)
    d$yc <- factor(cut(0.8 * sin(3 * d$x) + z, c(-Inf, 0, 0.8, Inf),
                       labels = c("lo", "mid", "hi")), ordered = TRUE)
  }
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
  d
}
cnt <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
for (k in ks) {
  d <- data_of(seed, k)
  t0 <- proc.time()[["elapsed"]]
  r <- cnt(frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g), data = d,
               family = cumulative(), REML = TRUE))
  t1 <- proc.time()[["elapsed"]]
  fit <- r$v
  s <- frmtmb:::sdr_of(fit)
  fi <- cnt(fitted(fit))
  se <- fi$v[, "Est.Error", ]
  set.seed(9)
  pr <- cnt(predict(fit, newdata = d[1:6, ], ndraws = 100))
  cat(sprintf(paste("RESULT k %d: code %d theta %.4g lost [%s] fit warn %d |",
                    "fitted NaN %d warn %d | predict warn %d %s | %.1f s\n"),
              k, fit$opt$convergence, fit$estimates$theta[1],
              paste(names(s$se_lost), s$se_lost, collapse = ","),
              length(r$w), sum(is.nan(se)), length(fi$w), length(pr$w),
              if (length(pr$w)) substr(pr$w[1], 1, 60) else "", t1 - t0))
}
