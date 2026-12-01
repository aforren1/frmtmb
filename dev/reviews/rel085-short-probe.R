# Short check of the 0.85.0 fix round: the centered sparse route of
# re_cov_ctx() on the branch a fit above joint_root_limit() takes (no
# dense centered joint_root; diag.cov.random by block solves), reached
# here with options(frmtmb.joint_root_max = 10). Per fit: route, ranef()
# and coef() Est.Error against the standardized twin, whether ranef() as
# first reader ran joint_reader_check() (cache$joint_checked), then a
# fitted() after it: joint_checked, the probe's loss, and its warnings.
#   Rscript dev/reviews/rel085-short-probe.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", format(packageVersion("frmtmb")), dirname(find.package("frmtmb")),
    "\n")
ns <- asNamespace("frmtmb")
warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(cnd) {
    w <<- c(w, class(cnd)[1L])
    invokeRestart("muffleWarning")
  }, message = function(cnd) invokeRestart("muffleMessage"))
  list(value = v, warnings = w)
}
year <- function(seed, s) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
    stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 2000 + s * z, y = eta + stats::rnorm(300))
}
ref <- function(fz, m, sx) {
  jc <- ns$get_joint_cov(fz)
  bj <- which(jc$names == "b"); fb <- which(jc$names == "beta")
  A <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
  list(re = t(vapply(1:20, function(l)
         sqrt(diag(ns$jc_quad(jc, A, bj[2 * l - 1:0]))), numeric(2))),
       co = t(vapply(1:20, function(l)
         sqrt(diag(ns$jc_quad(jc, cbind(A, A), c(fb, bj[2 * l - 1:0])))),
         numeric(2))))
}
rel <- function(a, b) max(abs(a / b - 1))
cat(sprintf("%-5s %-4s %-6s %-5s %-9s %-9s %-8s %-9s %-9s %s\n", "s", "seed",
            "route", "root", "ranef", "coef", "chk1st", "chkfit", "loss",
            "warnings (ranef | fitted)"))
for (s in c(1, 0.1, 0.01)) for (seed in 1:3) {
  d <- year(seed, s)
  m <- mean(d$x); sx <- stats::sd(d$x)
  dz <- d; dz$x <- (d$x - m) / sx
  fz <- suppressWarnings(frm(y ~ x + (1 + x | g), data = dz))
  rf <- ref(fz, m, sx)
  old <- options(frmtmb.joint_root_max = 10)
  fd <- suppressWarnings(suppressMessages(frm(y ~ x + (1 + x | g), data = d)))
  r1 <- warns(list(re = unname(ranef(fd)$g[, "Est.Error", ]),
                   co = unname(coef(fd)$g[, "Est.Error", ])))
  route <- ns$re_cov_ctx(fd)$route
  root <- !is.null(ns$sdr_joint_of(fd)$joint_root)
  chk1 <- isTRUE(fd$cache$joint_checked)
  r2 <- warns(fitted(fd))
  options(old)
  cat(sprintf("%-5g %-4d %-6s %-5s %-9.2e %-9.2e %-8s %-9s %-9.2e %s | %s\n",
              s, seed, route, root, rel(r1$value$re, rf$re),
              rel(r1$value$co, rf$co), chk1, isTRUE(fd$cache$joint_checked),
              fd$cache$joint_probe_loss %||% NA_real_,
              paste(unique(r1$warnings), collapse = ","),
              paste(unique(r2$warnings), collapse = ",")))
}
cat("SHORT PROBE END\n")
