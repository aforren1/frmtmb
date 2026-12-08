# Lane seremeas: sdreport()'s pdHess, the check's verdict and fit time on
# the cumulative designs of dev/seremeas-small.R, to pick test fixtures.
#   Rscript dev/seremeas-probe.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "arm", arm, "\n")
dat <- function(K, grp, seed, k) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  u <- stats::rnorm(ng, 0, 0.5)[d$g]
  cuts <- if (K == 2) c(-Inf, 0.4, Inf) else c(-Inf, 0, 0.8, Inf)
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n), cuts,
                     labels = c("lo", "mid", "hi")[seq_len(K)]),
                 ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:7) d[[paste0("x", j)]] <- d$x^j
  d
}
for (cs in list(c(2, 0, 1), c(2, 1, 2), c(3, 0, 3), c(3, 1, 1))) {
  for (k in 0:3) {
    d <- dat(cs[1], cs[2], cs[3], k)
    fo <- stats::as.formula(paste("yc ~", paste(paste0("x", 1:7),
                                                collapse = " + "),
                                  if (cs[2] == 1) "+ (1 | g)"))
    t0 <- proc.time()[["elapsed"]]
    fit <- suppressMessages(suppressWarnings(
      frm(fo, data = d, family = cumulative(), REML = TRUE)))
    s <- frmtmb:::sdr_of(fit)
    t1 <- proc.time()[["elapsed"]]
    dg <- diagnose(fit, quiet = TRUE)
    cat(sprintf("RESULT K %d grp %d seed %d k %d: sdreport pdHess %s | diagnose pdHess %s remeasured [%s] | lost [%s] | %.2f s\n",
                cs[1], cs[2], cs[3], k, format(s$pdHess), format(dg$pdHess),
                paste(dg$remeasured, collapse = ","),
                paste(names(s$se_lost), s$se_lost, collapse = ","), t1 - t0))
  }
}
