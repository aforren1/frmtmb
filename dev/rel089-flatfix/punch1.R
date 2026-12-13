# rel089 flat fix, punch list items 1 and 2 on the punch build:
# (a) test-se-reparam.R's nearly unidentified nonlinear body (seed 2,
#     A = 0.05): the flat verdict, and the objective along the flat
#     eigenvector out to about one reported SE of the named parameters;
# (b) d-nl-ridge-weakprior draw 0: vcov() of every outer parameter, the
#     flat verdict's names (theta_1 is on the ridge below the naming cut);
# (c) d-alias-ri-reml draws 0 to 4: vcov() and fitted() through both
#     terms, (1 | g) alone, and no group term.
#   Rscript dev/rel089-flatfix/punch1.R > dev/rel089-flatfix/punch1.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
source("dev/fitcorpus/lib.R")
q <- function(expr) withCallingHandlers(expr,
  warning = function(w) invokeRestart("muffleWarning"),
  message = function(m) invokeRestart("muffleMessage"))
# (a)
set.seed(2)
n <- 2000
d <- data.frame(x = stats::runif(n, 1, 2), z = stats::runif(n, 0, 10))
for (k in 1:6) d[[paste0("x", k)]] <- d$x^k
d$y <- sin(3 * d$x) + 0.05 * exp(-0.5 * d$z) + stats::rnorm(n, 0, 0.01)
f <- bf(y ~ b0 + b1 * x1 + b2 * x2 + b3 * x3 + b4 * x4 + b5 * x5 +
          b6 * x6 + A * exp(-k * z),
        b0 + b1 + b2 + b3 + b4 + b5 + b6 + A + k ~ 1, nl = TRUE)
l0 <- stats::lm(y ~ x1 + x2 + x3 + x4 + x5 + x6, data = d)
st <- list(beta = c(unname(stats::coef(l0)), 0.05, 0.5))
fit <- q(frm(f, data = d, start = st))
fl <- fit$cert$evidence$flat
an <- fit$cache$se_fit_an
cat("\n(a) level", fit$cert$level, " flat", fl$flat, " ratio", signif(fl$ratio, 3),
    " coords", fl$coords, " pars", paste(fl$pars, collapse = ", "), "\n")
cat("    SE tier", an$tier, " ev min/max", if (length(an$ev)) signif(min(an$ev) / max(abs(an$ev)), 3), "\n")
N <- attr(fl$pars, "null")
if (is.matrix(N)) {
  p <- fit$opt$par
  f0 <- as.numeric(fit$obj$fn(p))
  v <- N[, 1]
  # one reported SE of the named parameters, along the direction: the
  # step whose largest move on a named parameter equals its SE from the
  # full inverse of the verdict's Hessian
  H <- attr(fl$pars, "hess")
  V <- tryCatch(solve(H), error = function(e) NULL)
  on <- ns$outer_par_names(fit)
  sel <- on %in% attr(fl$pars, "outer")
  se <- if (!is.null(V)) sqrt(pmax(diag(V), 0)) else rep(NA, length(p))
  tmax <- min(se[sel] / abs(v[sel]), na.rm = TRUE)
  cat("    one SE along the direction: t =", signif(tmax, 3), "\n")
  for (fr in c(0.01, 0.1, 0.5, 1)) {
    t <- fr * tmax
    fp <- as.numeric(fit$obj$fn(p + t * v))
    fm <- as.numeric(fit$obj$fn(p - t * v))
    cat(sprintf("    t = %5.2f SE: f(+) - f0 = %.3e, f(-) - f0 = %.3e, relative %.3e\n",
                fr, fp - f0, fm - f0, max(abs(c(fp, fm) - f0)) / abs(f0)))
  }
}
# (b)
cs <- fc_load_cases("d-nl-ridge-weakprior")[[1]]
fr <- q(cs$fit(fc_draw_data(cs, 0)))
flr <- fr$cert$evidence$flat
cat("\n(b) d-nl-ridge-weakprior draw 0: level", fr$cert$level, " pars",
    paste(flr$pars, collapse = ", "), "\n")
se <- suppressWarnings(sqrt(diag(vcov(fr, full = TRUE))))
print(signif(se, 4))
# (c)
cs <- fc_load_cases("d-alias-ri-reml")[[1]]
for (k in 0:4) {
  dk <- fc_draw_data(cs, k)
  fa <- q(cs$fit(dk))
  se <- suppressWarnings(sqrt(diag(vcov(fa, full = TRUE))))
  nd <- dk[1:4, ]
  both <- q(fitted(fa, newdata = nd))[, "Est.Error"]
  one <- q(fitted(fa, newdata = nd, re_formula = ~ (1 | g)))[, "Est.Error"]
  none <- q(fitted(fa, newdata = nd, re_formula = NA))[, "Est.Error"]
  cat(sprintf("(c) alias k=%d level %s  SE %s | both %s | (1|g) %s | none %s\n", k,
              fa$cert$level, paste(signif(se, 4), collapse = " "),
              paste(signif(both, 5), collapse = " "), paste(signif(one, 3), collapse = " "),
              paste(signif(none, 5), collapse = " ")))
}
cat("PUNCH1 DONE\n")
