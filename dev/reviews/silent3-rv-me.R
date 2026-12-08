# Review of lane silent3: what marginaleffects says when a row's mean is NA.
#   Rscript dev/reviews/silent3-rv-me.R <before|after>
arm <- commandArgs(trailingOnly = TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/wt-silent3-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "marginaleffects",
    format(packageVersion("marginaleffects")), "arm", arm, "\n")
set.seed(7102)
n <- 800
J <- 30
d <- data.frame(x = stats::rnorm(n), g = factor(sample(J, n, TRUE)))
d$y <- exp(0.5 + 0.4 * d$x + stats::rnorm(n, 0, exp(
  -0.5 + stats::rnorm(J, 0, 0.3)[d$g])))
fit <- suppressWarnings(frm(bf(y ~ x, sigma ~ 1 + (1 | g)),
                            family = lognormal(), data = d))
nd <- data.frame(x = c(0, 0, 1), g = c("new", "3", "5"))
say <- function(tag, expr) {
  v <- withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " WARNING [", class(w)[1], "]: ",
        substr(gsub("\n", " ", conditionMessage(w)), 1, 200), "\n", sep = "")
    invokeRestart("muffleWarning")
  })
  v <- as.data.frame(v)
  cols <- intersect(c("term", "contrast", "estimate", "std.error"), names(v))
  cat(tag, ":\n")
  print(v[, cols, drop = FALSE])
}
say("avg_predictions", marginaleffects::avg_predictions(
  fit, newdata = nd, allow_new_levels = TRUE))
say("avg_comparisons x", marginaleffects::avg_comparisons(
  fit, newdata = nd, variables = "x", allow_new_levels = TRUE))
say("comparisons x", marginaleffects::comparisons(
  fit, newdata = nd, variables = "x", allow_new_levels = TRUE))
say("avg_slopes x", marginaleffects::avg_slopes(
  fit, newdata = nd, variables = "x", allow_new_levels = TRUE))
cat("DONE\n")
