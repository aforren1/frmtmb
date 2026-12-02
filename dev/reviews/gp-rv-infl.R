# Reviewer of lane gp, 6195: influence() deletion refits against the
# weight-0 reference (the full frame, so the full data's gp() scale), as
# dev/gp-infl.R, on gp(by = g) (exact and k = 8), two gp() terms on one
# covariate, and gp(x1, x2, k = 5). 40 rows, set.seed(61950). Rows deleted:
# the largest x overall, the largest x of level b, and the first row.
# Columns compared: interop_coef_vector() and theta.
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
set.seed(61950)
n <- 40
d <- data.frame(x = sort(runif(n, 0, 10)), x2 = runif(n, 0, 10),
                g = factor(sample(c("a", "b"), n, TRUE)))
d$y <- sin(d$x) + 0.5 * (d$g == "b") * cos(d$x) + 0.3 * rnorm(n)
d$w <- 1
q <- function(expr) suppressWarnings(suppressMessages(expr))
forms <- list(
  by_exact = "y ~ g + gp(x, by = g)",
  by_k = "y ~ g + gp(x, by = g, k = 8)",
  two_k = "y ~ gp(x, k = 10) + gp(x, k = 6, c = 1.5)",
  dim2_k = "y ~ gp(x, x2, k = 5)")
vec <- function(f) c(frmtmb:::interop_coef_vector(f, simplex = FALSE), f$estimates$theta)
dels <- c(n, max(which(d$g == "b")), 1L)
for (nm in names(forms)) {
  fo <- as.formula(forms[[nm]])
  fow <- as.formula(sub("^y ~", "y | weights(w) ~", forms[[nm]]))
  fit <- tryCatch(q(frm(bf(fo), data = d, family = gaussian())), error = function(e) e)
  if (inherits(fit, "error")) { cat("INFL", nm, "ERROR", conditionMessage(fit), "\n"); next }
  inf <- tryCatch(q(influence(fit)), error = function(e) e)
  if (inherits(inf, "error")) { cat("INFL", nm, "influence ERROR", conditionMessage(inf), "\n"); next }
  st <- list(beta = fit$estimates$beta, betad = fit$estimates$betad,
             theta = fit$estimates$theta)
  for (i in dels) {
    di <- d; di$w[i] <- 0
    held <- vec(q(frm(bf(fow), data = di, family = gaussian(), start = st)))
    fresh <- vec(q(frm(bf(fo), data = d[-i, ], family = gaussian(), start = st)))
    got <- c(inf$fixed[i, ], inf$theta[i, ])
    cat(sprintf("INFL %s del %d (x %.3f g %s) | len %d/%d | max|infl-held| %.3e | max|infl-fresh| %.3e | max|held-fresh| %.3e\n",
                nm, i, d$x[i], d$g[i], length(got), length(held),
                if (length(got) == length(held)) max(abs(got - held)) else NA,
                if (length(got) == length(fresh)) max(abs(got - fresh)) else NA,
                max(abs(held - fresh))))
  }
  flush.console()
}
cat("DONE\n")
