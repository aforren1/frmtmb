# Where sanitize_model_specific() does not see the rows: newdata built by
# datagrid(), and get_predict() reached through get_predict_error().
.libPaths(c("C:/Users/adf44/source/r/wt-silent3-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
set.seed(7102)
n <- 800
J <- 30
d <- data.frame(x = stats::rnorm(n), g = factor(sample(J, n, TRUE)))
d$y <- exp(0.5 + 0.4 * d$x + stats::rnorm(n, 0, exp(
  -0.5 + stats::rnorm(J, 0, 0.3)[d$g])))
fit <- suppressWarnings(frm(bf(y ~ x, sigma ~ 1 + (1 | g)),
                            family = lognormal(), data = d))
show <- function(tag, expr) {
  r <- tryCatch(suppressWarnings(expr), error = function(e) e)
  if (inherits(r, "error")) {
    cat(tag, "ERROR [", paste(class(r), collapse = ","), "]\n  ",
        substr(gsub("\n", " ", conditionMessage(r)), 1, 400), "\n")
  } else {
    cat(tag, "RAN:", format(r$estimate, digits = 10), "\n")
  }
}
show("datagrid", marginaleffects::predictions(
  fit, newdata = marginaleffects::datagrid(x = 0, g = "new"),
  allow_new_levels = TRUE))
nd <- data.frame(x = c(0, 0, 1), g = c("new", "3", "5"), rowid = 1:3)
show("get_predict_error", marginaleffects:::get_predict_error(
  fit, newdata = nd, type = "response", allow_new_levels = TRUE))
