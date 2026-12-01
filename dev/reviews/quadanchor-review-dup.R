# Review of lane quadanchor: how many rule tapes does score() make in one
# run-off fit, and how many of them repeat a point already scored?
#   Rscript quadanchor-review-dup.R <k>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
keys <- character()
secs <- numeric()
orig <- get("escape_stationary", ns)
unlockBinding("escape_stationary", ns)
assign("escape_stationary", function(obj, opt, frame, control, bounds,
                                     par_units = NULL, verbose = 0L,
                                     tally = NULL, score = NULL) {
  if (is.function(score)) {
    s0 <- score
    score <- function(par) {
      keys <<- c(keys, paste(sprintf("%a", par), collapse = ","))
      t0 <- proc.time()[["elapsed"]]
      v <- s0(par)
      secs <<- c(secs, proc.time()[["elapsed"]] - t0)
      v
    }
  }
  orig(obj, opt, frame, control, bounds, par_units, verbose, tally, score)
}, ns)
set.seed(1001)
d <- data.frame(x = rnorm(60), g = factor(rep(1:15, each = 4)))
d$y <- 0.5 * d$x + rnorm(15, 0, 0.8)[d$g] + rnorm(60)
d$y <- d$y * (1 + 2e-15 * as.integer(a[1]))
t0 <- proc.time()[["elapsed"]]
fit <- suppressWarnings(frm(bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1),
                            family = skew_normal(), data = d,
                            quadrature = TRUE,
                            start = list(betad = c(0, 0))))
cat(sprintf("fit %.1f s; score calls %d, distinct points %d, repeats %d; score seconds %.1f (repeats %.1f)\n",
            proc.time()[["elapsed"]] - t0, length(keys),
            length(unique(keys)), sum(duplicated(keys)), sum(secs),
            sum(secs[duplicated(keys)])))
cat("END\n")
