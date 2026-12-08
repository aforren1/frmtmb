# Lane slopes2, items 5798 and 6193: the joint covariance of a centered
# random slope read above the dense factor's limit and on a repaired
# covariance, against the twin on the standardized column.
#   part A: y ~ x + (1 + x | g), x = 2000 + s z (test-slope-center.R's
#     year_data), seeds 11 and 12, options(frmtmb.joint_root_max = 10)
#     so that these small fits take the route above the limit: fitted()
#     SEs, ranef() conditional SDs, vcov(full = TRUE)'s fixed block and
#     hypothesis() SE, as the largest |ratio - 1|, and the warnings.
#   part B: the quadratic in a year (seeds 7 to 9, s = 3), whose standard
#     error check repairs the covariance (cov_fixed_prop), at the default
#     limit: fitted() SEs against the twin, and the route taken.
# Usage: Rscript dev/slopes2-jmeas.R <lib|base> <A|B>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "part", a[2], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
quiet <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1])
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
rel <- function(a, b) max(abs(a / b - 1))
if (a[2] == "A") {
  options(frmtmb.joint_root_max = 10)
  for (s in c(3, 1, 0.3, 0.1, 0.03, 0.01)) for (seed in c(11, 12)) {
    d <- year_data(seed, s)
    m <- mean(d$x)
    sx <- stats::sd(d$x)
    dz <- d
    dz$x <- (d$x - m) / sx
    f <- quiet(frm(y ~ x + (1 + x | g), data = d))
    fz <- suppressMessages(frm(y ~ x + (1 + x | g), data = dz))
    t0 <- proc.time()[["elapsed"]]
    fs <- quiet(fitted(f$v)[, "Est.Error"])
    tf <- proc.time()[["elapsed"]] - t0
    rf <- rel(fs$v, fitted(fz)[, "Est.Error"])
    cs <- quiet(ranef(f$v)$g[, "Est.Error", ])
    jc <- ns$get_joint_cov(fz)
    bj <- which(jc$names == "b")
    A <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
    ref <- t(vapply(seq_len(nrow(cs$v)), function(l) {
      sqrt(diag(ns$jc_quad(jc, A, bj[2 * l - 1:0])))
    }, numeric(2)))
    rc <- max(abs(cs$v / ref - 1))
    # the mean at x's mean through hypothesis(): Intercept + m * slope
    h <- quiet(hypothesis(f$v, paste0("Intercept + ", format(m, digits = 17),
                                      " * x = 0")))
    hz <- hypothesis(fz, "Intercept = 0")
    rh <- abs(h$v$hypothesis$Est.Error / hz$hypothesis$Est.Error - 1)
    sp <- ns$jc_is_sparse(ns$get_joint_cov(f$v))
    cat(sprintf(paste("s %-4g seed %d rb %-5s | fitted SE %.2e (%.2f s)",
                      "| condSD %.2e | hypothesis SE %.2e | sparse %-5s",
                      "| fit warn %d, reader warn %s\n"),
                s, seed, !is.null(f$v$opt$prefit_point), rf, tf, rc, rh, sp,
                length(f$w), paste(unique(c(fs$w, cs$w, h$w)),
                                   collapse = ",")))
  }
}
if (a[2] == "B") {
  fo <- y ~ x + I(x^2) + (1 + x | g)
  for (seed in 7:9) {
    d <- year_data(seed, 3)
    dz <- d
    dz$x <- (d$x - mean(d$x)) / stats::sd(d$x)
    f <- quiet(frm(fo, data = d))
    fz <- suppressMessages(frm(fo, data = dz))
    fs <- quiet(fitted(f$v)[, "Est.Error"])
    s <- ns$sdr_of(f$v)
    jc <- ns$get_joint_cov(f$v)
    cat(sprintf(paste("seed %d rb %-5s prop %-5s root %-5s sparse %-5s",
                      "probe %s | fitted SE %.2e | warn %s\n"),
                seed, !is.null(f$v$opt$prefit_point),
                !is.null(s$cov_fixed_prop), !is.null(s$joint_root),
                ns$jc_is_sparse(jc),
                format(f$v$cache$joint_probe_loss %||% NA, digits = 2),
                rel(fs$v, fitted(fz)[, "Est.Error"]),
                paste(unique(c(f$w, fs$w)), collapse = ",")))
  }
}
cat("END\n")
