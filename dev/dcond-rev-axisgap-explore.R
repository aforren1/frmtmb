# Reviewer (d089 dcond): explore one draw of the axis-gap case to set up
# the falsification run. Run from the worktree root.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 200, digits = 15)
gap_data <- function(k) {
  set.seed(7)
  d <- data.frame(x = stats::runif(300, 1, 2),
                  g = factor(rep(seq_len(30), length.out = 300)),
                  z = stats::rnorm(300))
  u <- stats::rnorm(30, 0, 0.5)[d$g]
  s <- stats::rnorm(30, 0, 0.1)[d$g]
  d$v <- 2000 + 3 * d$z
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u + s * d$z) + stats::rlogis(300),
                     c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
                 ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:7) d[[paste0("x", j)]] <- d$x^j
  d
}
d <- gap_data(1)
t0 <- proc.time()[["elapsed"]]
fit <- frm(yc ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 + v | g),
           family = cumulative(), data = d, REML = TRUE)
cat("fit seconds", proc.time()[["elapsed"]] - t0, "\n")
print(fit$opt$par)
print(fit$opt$objective)
print(fit$par_units)
str(par_template(fit))
pl <- fit$obj$env$parList(fit$opt$par)
str(pl)
print(fit$obj$env$random)
