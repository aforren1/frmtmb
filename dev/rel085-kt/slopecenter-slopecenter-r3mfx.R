# rel085 key-table copy (lane slopecenter) of dev/slopecenter-r3mfx.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - .libPaths: c(rellib-r24, user lib) (was wt-slopecenter-lib, rellib-r23, user lib)
#   - setwd(): frmtmb-wt-slopecenter -> frmtmb-wt-rel085
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Lane slopecenter, fix round 3, F1/F2: marginaleffects predictions()
# (vcov = TRUE and ~ g) against the twin, beside the cancellation of the
# in-sample rows, kappa = max |a| |V| |a|' / a' V a, over the joint
# covariance get_joint_cov() returns, and emmeans' SE of the marginal
# mean against the twin's (x held at its mean).
.libPaths(c("C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel085")
suppressPackageStartupMessages({library(frmtmb); library(marginaleffects)
  library(emmeans)})
ns <- asNamespace("frmtmb")
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
mkd <- function(seed, c0, s) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = c0 + s * z, y = eta + rnorm(300))
}
rel <- function(a, b) max(abs(a - b) / abs(b))
q <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
for (cs in list(c(40, 10), c(2000, 300), c(2000, 3), c(2000, 1),
                c(2000, 0.3), c(2000, 0.1), c(2000, 0.03), c(2000, 0.01))) {
  for (seed in 11:12) {
    d <- mkd(seed, cs[1], cs[2])
    dz <- d; dz$x <- (d$x - mean(d$x)) / sd(d$x)
    f <- q(frm(y ~ x + (1 + x | g), data = d))$v
    fz <- q(frm(y ~ x + (1 + x | g), data = dz))$v
    jc <- ns$get_joint_cov(f)
    V <- if (!is.null(jc$root)) tcrossprod(jc$root) else as.matrix(jc$V)
    L <- ns$joint_probe_rows(f, jc$names)
    kap <- max(rowSums((L %*% abs(V)) * abs(L)) / rowSums((L %*% V) * L))
    a1 <- q(predictions(f)); b1 <- suppressWarnings(predictions(fz))
    a2 <- q(predictions(f, vcov = ~ g)); b2 <- suppressWarnings(predictions(fz, vcov = ~ g))
    e1 <- q(summary(emmeans(f, ~ 1, at = list(x = mean(d$x)))))
    e2 <- suppressWarnings(summary(emmeans(fz, ~ 1, at = list(x = 0))))
    cat(sprintf(paste("x = %g + %g z seed %d rb %-5s kappa %.1e | TRUE %.1e (%s)",
                      "| ~g %.1e (%s) | emmeans %.1e (%s)\n"),
                cs[1], cs[2], seed, !is.null(f$opt$prefit_point), kap,
                suppressWarnings(rel(a1$v$std.error, b1$std.error)),
                paste(unique(a1$w), collapse = ","),
                suppressWarnings(rel(a2$v$std.error, b2$std.error)),
                paste(unique(a2$w), collapse = ","),
                rel(e1$v$SE, e2$SE), paste(unique(e1$w), collapse = ",")))
  }
}
