# Review of lane gpby: gpby-rv-grid.R rows (same data) with a reference: the
# best of 5 theta starts per gp() block (bypasses the start scan, so it is
# the same on both arms), and the default fit's warning messages.
#   Rscript dev/reviews/gpby-rv-ref.R <arm before|after> <classes> <seeds>
args <- commandArgs(TRUE)
arm <- args[1]
libs <- switch(arm,
  after = c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25"),
  before = c("C:/Users/adf44/source/r/uplib-r87",
             "C:/Users/adf44/source/r/rellib-r25"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
classes <- strsplit(args[2], ",")[[1]]
seeds <- eval(parse(text = args[3]))
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = w)
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x),
               step = function(x) 2 * (x > 5) - 1)
mk <- function(cl, x, f, n) {
  z <- rnorm(n)
  x2 <- round(runif(n, 0, 10), 4)
  g2 <- factor(sample(c("a", "b"), n, TRUE))
  g3 <- factor(sample(c("a", "b", "c"), n, TRUE))
  g3u <- factor(sample(c("a", "b", "c"), n, TRUE, prob = c(0.47, 0.47, 0.06)))
  if (nlevels(droplevels(g3u)) < 3L) g3u[1:2] <- "c"
  switch(cl,
    by3 = list(d = data.frame(x = x, g = g3,
                              y = f(x) * c(1, -1, 0.5)[g3] + 0.02 * rnorm(n)),
               fo = bf(y ~ g + gp(x, by = g)), fam = gaussian()),
    by3u = list(d = data.frame(x = x, g = g3u,
                               y = f(x) + 0.05 * rnorm(n)),
                fo = bf(y ~ g + gp(x, by = g)), fam = gaussian()),
    byhn = list(d = data.frame(x = x, g = g2, y = f(x) + 0.3 * rnorm(n)),
                fo = bf(y ~ g + gp(x, by = g)), fam = gaussian()),
    bymix = list(d = data.frame(x = x, x2 = x2, g = g2,
                                y = f(x) + 0.5 * cos(x2) + 0.05 * rnorm(n)),
                 fo = bf(y ~ g + gp(x, by = g) + gp(x2, k = 10)),
                 fam = gaussian()),
    byiso = list(d = data.frame(x = x, x2 = x2, g = g2,
                                y = f(x) + 0.3 * cos(x2) + 0.05 * rnorm(n)),
                 fo = bf(y ~ g + gp(x, x2, by = g, iso = FALSE)),
                 fam = gaussian()),
    zby = list(d = data.frame(x = x, x2 = x2, g = g2,
                              y = f(x) + 0.5 * cos(x2) + 0.05 * rnorm(n)),
               fo = bf(y ~ gp(x2) + gp(x, by = g)), fam = gaussian()),
    pois2 = list(d = data.frame(x = x, x2 = x2,
                                y = rpois(n, exp(f(x) / 2 + 0.5 * cos(x2) + 1))),
                 fo = bf(y ~ gp(x) + gp(x2)), fam = poisson()),
    binby = list(d = data.frame(x = x, g = g2,
                                y = rbinom(n, 10, plogis(f(x) / 1.5))),
                 fo = bf(y | trials(10) ~ g + gp(x, by = g)),
                 fam = binomial()),
    gamby = list(d = data.frame(x = x, z = z, g = g2,
                                y = rgamma(n, shape = 5,
                                           rate = 5 / exp(f(x) / 2 + 1))),
                 fo = bf(y ~ g + gp(x, by = g), shape ~ z),
                 fam = Gamma(link = "log")))
}
for (cl in classes) for (seed in seeds) for (cn in names(curves)) {
  for (n in c(40L, 80L)) {
    set.seed(91000 + seed * 37 + n)
    x <- sort(round(runif(n, 0, 10), 4))
    m <- mk(cl, x, curves[[cn]], n)
    msgs <- character(0)
    f0 <- withCallingHandlers(tryCatch(frm(m$fo, data = m$d, family = m$fam),
                                       error = function(e) e),
      warning = function(c) {
        msgs <<- c(msgs, paste0(class(c)[1], ": ",
                                gsub("\n", " ", substr(conditionMessage(c), 1, 160))))
        invokeRestart("muffleWarning")
      },
      message = function(c) invokeRestart("muffleMessage"))
    if (inherits(f0, "error")) next
    ll <- as.numeric(logLik(f0))
    ref <- -Inf
    th0 <- f0$estimates$theta
    for (rho0 in c(0.1, 0.3, 1, 3, 8)) {
      th <- th0
      for (b in f0$frame$re_blocks) {
        if (b$covstruct %in% c("gp", "hsgp")) {
          th[b$theta_idx[1]] <- 0
          th[b$theta_idx[-1]] <- log(rho0)
        }
      }
      r2 <- fitq(m$fo, data = m$d, family = m$fam, start = list(theta = th))
      if (inherits(r2$fit, "error")) next
      v <- as.numeric(logLik(r2$fit))
      if (is.finite(v) && v > ref) ref <- v
    }
    cat(sprintf("REF %s %s %d %d | ll %.6f conv %d | ref %.6f | gap %.4f\n",
                cl, cn, n, seed, ll, f0$opt$convergence, ref, ref - ll))
    for (mm in unique(msgs)) cat("   WARN", mm, "\n")
    flush.console()
  }
}
cat("REF DONE\n")
