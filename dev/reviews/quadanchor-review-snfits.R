# Review of lane quadanchor: ordinary skew_normal() fits, whose alpha * z
# stays inside +-1000 or crosses it on one outlier, on one library. Saves
# logLik, estimates and SEs for a bitwise compare across arms.
#   Rscript quadanchor-review-snfits.R <lib|base> <out.rds>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
set.seed(31)
n <- 200
d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:20, each = 10)),
                w = stats::runif(n, 0.5, 2))
d$y <- 1 + 0.5 * d$x + stats::rnorm(20, 0, 0.6)[d$g] + sn(n, 4)
d$c <- 0L
d$c[d$y > stats::quantile(d$y, 0.9)] <- 1L
d2 <- d
# one row far on the short side of a right skew: alpha * z past -1000
d2$y[7] <- d2$y[7] - 60
cases <- list(
  fixed = function() frm(y ~ x, family = skew_normal(), data = d),
  dpars = function() frm(bf(y ~ x, sigma ~ x, alpha ~ x),
                         family = skew_normal(), data = d),
  laplace = function() frm(y ~ x + (1 | g), family = skew_normal(),
                           data = d),
  quad = function() frm(y ~ x + (1 | g), family = skew_normal(), data = d,
                        quadrature = TRUE),
  cens = function() frm(y | cens(c) ~ x, family = skew_normal(), data = d),
  weights = function() frm(y | weights(w) ~ x, family = skew_normal(),
                           data = d),
  outlier = function() frm(y ~ x, family = skew_normal(), data = d2,
                           start = list(betad = c(0, 8))),
  outlier_re = function() frm(y ~ x + (1 | g), family = skew_normal(),
                              data = d2, start = list(betad = c(0, 8)))
)
out <- list()
for (nm in names(cases)) {
  w <- character()
  f <- withCallingHandlers(cases[[nm]](),
    warning = function(x) {
      w <<- c(w, paste0(class(x)[1], ": ", substr(conditionMessage(x), 1,
                                                  100)))
      invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage"))
  se <- tryCatch(sqrt(diag(vcov(f))), error = function(e) NA_real_)
  out[[nm]] <- list(ll = as.numeric(logLik(f)), par = f$opt$par, se = se,
                    code = f$opt$convergence, warn = w,
                    lp = tryCatch(log_lik(f), error = function(e) NULL))
  cat(sprintf("CASE %-10s ll %.17g code %d alpha %s nwarn %d\n", nm,
              out[[nm]]$ll, f$opt$convergence,
              paste(format(f$opt$par[names(f$opt$par) == "betad"],
                           digits = 6), collapse = ","), length(w)))
  for (x in w) cat("  WARN", x, "\n")
}
saveRDS(out, a[2])
cat("END\n")
