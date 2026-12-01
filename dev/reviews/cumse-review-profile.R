# Review of lane cumse: the data of item 4915 fitted with
# control(profile = TRUE) (ML, coefficients inner), with and without the
# group term; fitted() and summary() SEs of the two compared.
#   Rscript cumse-review-profile.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
quiet <- function(expr, tag) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 200), "\n", sep = "")
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
}
set.seed(2)
ng <- 30L
n <- 300L
d <- data.frame(x = stats::runif(n, 1, 2),
                g = factor(rep(seq_len(ng), length.out = n)),
                f = factor(rep(c("a", "b"), length.out = n)))
d$u <- stats::rnorm(ng, 0, 0.5)[d$g]
d$e <- stats::rnorm(n, 0, 0.3)
d$z <- stats::rlogis(n)
eta0 <- sin(3 * d$x) + d$u + 0.3 * (d$f == "b")
d$yc <- factor(cut(0.8 * eta0 + d$z, c(-Inf, 0, 0.8, Inf),
                   labels = c("lo", "mid", "hi")), ordered = TRUE)
for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
ctl <- frmtmb_control(profile = TRUE)
fit <- quiet(frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g), data = d,
                 family = cumulative(), control = ctl), "fit")
ref <- quiet(frm(yc ~ x1 + x2 + x3 + x4 + x5, data = d,
                 family = cumulative(), control = ctl), "ref")
s <- frmtmb:::sdr_of(fit)
cat("lost:", paste(names(s$se_lost), s$se_lost), " theta",
    fit$estimates$theta, "\n")
a <- quiet(fitted(fit), "fitted")[, "Est.Error", ]
b <- quiet(fitted(ref), "fitted ref")[, "Est.Error", ]
cat(sprintf("RESULT %s fitted max %.4g ref max %.4g rel %.3e NaN %d\n", arm,
            max(a, na.rm = TRUE), max(b), max(abs(a / b - 1), na.rm = TRUE),
            sum(is.na(a))))
sa <- quiet(summary(fit), "summary")$fixed[, "Est.Error"]
sb <- quiet(summary(ref), "summary ref")$fixed[, "Est.Error"]
cat(sprintf("RESULT %s summary rel %.3e\n", arm, max(abs(sa / sb - 1))))
