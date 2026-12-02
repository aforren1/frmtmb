# Reviewer of lane smallsilent, item 6254: why the observed rows of the
# mixed call (smallsilent-rv-same.R) are not identical to the
# observed-only call. Lane build only.
#   Rscript smallsilent-rv-mixdiag.R
.libPaths(c("C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
set.seed(100)
d <- data.frame(x = rnorm(60), g = factor(rep(1:30, each = 2)),
                h = factor(rep(1:6, 10)))
d$y <- 1 + 0.5 * d$x + rnorm(30)[d$g] + rnorm(6, 0, 0.7)[d$h] +
  rnorm(60, sd = 2)
f2 <- suppressMessages(frm(bf(y ~ x + (1 + x | g) + (1 | h)),
                           family = gaussian(), data = d))
ic <- list(x = c(-1, 0, 1))
run <- function(cond) suppressMessages(conditional_effects(
  f2, "x", int_conditions = ic, band = "boot", boot = 30, seed = 6,
  re_formula = NULL, conditions = cond))
cm <- data.frame(g = c("10", NA, "99"), h = c("2", "2", NA))
rownames(cm) <- c("obs", "gunset", "new")
for (sets in list(c("obs", "gunset", "new"), c("obs", "gunset"),
                  c("obs", "new"), "obs")) {
  ce <- run(cm[sets, , drop = FALSE])
  e <- ce[[1]]
  bt <- attr(ce, "boot")$t
  o <- e[e$cond__ == "obs", ]
  cat(sprintf("%-18s obs lower %s upper %s | NA replicates %d of %d | kept %s\n",
              paste(sets, collapse = "+"),
              paste(sprintf("%.6f", o$lower__), collapse = " "),
              paste(sprintf("%.6f", o$upper__), collapse = " "),
              sum(apply(is.na(bt), 1, any)), nrow(bt),
              paste(attr(ce, "boot")$ce_kept, collapse = ",")))
}
cat("done\n")
