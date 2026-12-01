# Review of lane smoothsd: smre seed 20 under the "stopup" rule of
# smoothsd-review-startrule.R, traced (what the rule returns, and the fit
# after it). Lane build. Usage: Rscript <this>
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
src <- readLines("dev/reviews/smoothsd-review-startrule.R")
i0 <- grep("^mk_rule <- function", src)
i1 <- grep("^rules <- list", src) - 1L
eval(parse(text = src[i0:i1]))
rule <- mk_rule("stopup")
traced <- function(fit, ...) {
  r <- rule(fit, ...)
  cat("rule returned:", if (is.null(r)) "NULL" else
        sprintf("objective %.6f theta %s", r$objective,
                paste(sprintf("%.3f", r$par[names(r$par) == "theta"]),
                      collapse = " ")), "\n")
  r
}
utils::assignInNamespace("smooth_sd_refit", traced, "frmtmb")
set.seed(20)
n <- 200
x <- runif(n); g <- factor(cut(x, 10))
d <- data.frame(x, g, y = 0.5 * x + rnorm(10, 0, 0.2)[g] + rnorm(n, 0, 0.6))
f <- frm(bf(y ~ s(x) + (1 | g)), data = d,
         control = frmtmb_control(verbose = TRUE))
cat("final ll", as.numeric(logLik(f)), "theta", f$estimates$theta, "\n")
