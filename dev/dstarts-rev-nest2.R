# Reviewer follow-up to dstarts-rev-nest.R: the reported point and
# objective of the forced-start nested fit, against (a) the default-start
# nested fit, (b) the Laplace objective at the reported point, for the
# same data. Seeds as in dstarts-rev-nest.R.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(frmtmb)
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
sim <- function(seed) {
  set.seed(seed)
  ng <- 12; nt <- 8; n <- ng * nt
  d <- data.frame(ga = factor(rep(seq_len(ng), each = nt)),
                  gb = factor(rep(c("i", "ii"), length.out = n)),
                  x = rnorm(n))
  ab <- interaction(d$ga, d$gb, drop = TRUE)
  d$eta <- 0.2 + 0.5 * d$x + rnorm(ng, 0, 0.7)[d$ga] + rnorm(nlevels(ab), 0, 0.6)[ab]
  d$y <- d$eta + RTMBdist::rskewnorm2(n, 0, 1, 5)
  d
}
fo <- bf(y ~ x + (1 | ga / gb))
for (seed in c(20261209, 20261211)) {
  d <- sim(seed)
  tpl <- par_template(fo, data = d, family = skew_normal())
  st <- unclass(tpl)
  for (cp in names(st)) {
    nm <- names(st[[cp]])
    if (!is.null(nm)) st[[cp]][grepl("alpha", nm)] <- 0
  }
  cat("\nseed", seed, " start components:", paste(names(st), collapse = ","), "\n")
  cat(" alpha entries set to 0:", paste(unlist(lapply(st, function(z) names(z)[grepl("alpha", names(z))])), collapse = ","), "\n")
  forced <- suppressWarnings(suppressMessages(frm(fo, data = d, family = skew_normal(),
                                                  quadrature = TRUE, start = st)))
  dflt <- suppressWarnings(suppressMessages(frm(fo, data = d, family = skew_normal(),
                                                quadrature = TRUE)))
  lap_forced <- suppressWarnings(suppressMessages(frm(fo, data = d, family = skew_normal(),
                                                      start = st)))
  lap <- suppressWarnings(suppressMessages(frm(fo, data = d, family = skew_normal())))
  cat(" forced-start nested: objective", format(forced$opt$objective, digits = 10),
      " code", forced$opt$convergence, " logLik", format(as.numeric(logLik(forced)), digits = 10), "\n")
  cat("   par:", paste(names(forced$opt$par), format(forced$opt$par, digits = 5), sep = "=", collapse = " "), "\n")
  cat(" default-start nested: objective", format(dflt$opt$objective, digits = 10),
      " code", dflt$opt$convergence, "\n")
  cat("   par:", paste(names(dflt$opt$par), format(dflt$opt$par, digits = 5), sep = "=", collapse = " "), "\n")
  cat(" Laplace forced start: objective", format(lap_forced$opt$objective, digits = 10), "\n")
  cat(" Laplace default:      objective", format(lap$opt$objective, digits = 10), "\n")
  # the Laplace objective at the forced nested fit's reported point
  v <- tryCatch(as.numeric(lap$obj$fn(forced$opt$par)), error = function(e) NA_real_)
  cat(" Laplace objective at the forced nested point:", format(v, digits = 10), "\n")
}
cat("done\n")
