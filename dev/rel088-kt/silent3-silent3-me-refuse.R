# The six marginaleffects calls on the review's case (lognormal,
# sigma ~ 1 + (1 | g), seed 7102): with a new level (nd) and without
# (nd2), vcov TRUE and FALSE. Prints each estimate, or the error's class
# and the start of its message.
#   Rscript dev/silent3-me-refuse.R <before|after>
arm <- commandArgs(trailingOnly = TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/rellib-r28", libs[-1])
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
nd2 <- data.frame(x = c(0, 1), g = c("3", "5"))
me <- asNamespace("marginaleffects")
calls <- c("predictions", "avg_predictions", "comparisons",
           "avg_comparisons", "slopes", "avg_slopes")
for (fn in calls) {
  for (vc in c(TRUE, FALSE)) {
    for (k in c("nd", "nd2")) {
      args <- list(fit, newdata = get(k), vcov = vc)
      if (k == "nd") args$allow_new_levels <- TRUE
      if (!fn %in% c("predictions", "avg_predictions")) args$variables <- "x"
      r <- tryCatch(suppressWarnings(do.call(get(fn, me), args)),
                    error = function(e) e)
      if (inherits(r, "error")) {
        cat(sprintf("%-16s vcov %-5s %-3s ERROR [%s] %s\n", fn, vc, k,
                    paste(class(r), collapse = ","),
                    substr(gsub("\n", " ", conditionMessage(r)), 1, 120)))
      } else {
        cat(sprintf("%-16s vcov %-5s %-3s %s\n", fn, vc, k,
                    paste(format(r$estimate, digits = 10), collapse = " ")))
      }
    }
  }
}
