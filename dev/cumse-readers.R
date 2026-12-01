# Lane cumse, item 4915: the other readers of the cumulative REML fit of
# seed 2 (dev/cumse-cumlost.R), each with the warnings it gives: predict()
# draws, posterior_epred() and conditional_effects(), beside the same
# model without the group term (the reference of the test).
#   Rscript dev/cumse-readers.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib", dirname(find.package("frmtmb")), "\n")
say <- function(tag, expr) {
  withCallingHandlers(expr, warning = function(w) {
    cat(tag, "W:", substr(conditionMessage(w), 1, 160), "\n")
    invokeRestart("muffleWarning")
  }, message = function(m) {
    cat(tag, "M:", substr(conditionMessage(m), 1, 160), "\n")
    invokeRestart("muffleMessage")
  })
}
set.seed(2)
d <- data.frame(x = stats::runif(300, 1, 2),
                g = factor(rep(1:30, length.out = 300)),
                f = factor(rep(c("a", "b"), length.out = 300)))
for (k in 1:5) d[[paste0("x", k)]] <- d$x^k
eta <- sin(3 * d$x) + stats::rnorm(30, 0, 0.5)[d$g] + 0.3 * (d$f == "b")
invisible(stats::rnorm(300, 0, 0.3))
d$yc <- factor(cut(0.8 * eta + stats::rlogis(300), c(-Inf, 0, 0.8, Inf),
                   labels = c("lo", "mid", "hi")), ordered = TRUE)
fit <- say("fit", frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g), data = d,
                      family = cumulative(), REML = TRUE))
ref <- say("ref", frm(yc ~ x1 + x2 + x3 + x4 + x5, data = d,
                      family = cumulative(), REML = TRUE))
nd <- d[c(1:6, 151:156), ]
for (nm in c("fit", "ref")) {
  m <- get(nm)
  set.seed(9)
  pr <- say(paste(nm, "predict"), predict(m, newdata = nd, ndraws = 400))
  cat(nm, "predict dims", dim(pr), "\n")
  ce <- say(paste(nm, "conditional_effects"),
            conditional_effects(m, "x1", categorical = TRUE))
  e <- ce[[1]]
  cat(nm, "conditional_effects se__: max", format(max(e$se__), digits = 5),
      " n", nrow(e), "\n")
}
