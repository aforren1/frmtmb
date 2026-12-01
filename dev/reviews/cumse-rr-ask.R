# Re-review of lane cumse, fix round 2: on singular gaussian REML fits (sd at
# 0), is the theta row asked by se_axis_remeasure(), and what does asking
# cost? Prints diag/noise and noise/largest diagonal of the fit-time
# Hessian, and the objective evaluations and seconds se_axis_remeasure()
# spends when called on it.
#   Rscript cumse-rr-ask.R <design: g1 | g5 | gauss0> <n> <ng> <seed>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
n <- as.integer(a[2]); ng <- as.integer(a[3]); set.seed(as.integer(a[4]))
if (a[1] == "g5") {
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
  d$y <- sin(3 * d$x) + stats::rnorm(n, 0, 0.3)
  fo <- y ~ x1 + x2 + x3 + x4 + x5 + (1 | g)
} else if (a[1] == "g1") {
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  d$x1 <- d$x
  d$y <- sin(3 * d$x) + stats::rnorm(n, 0, 0.3)
  fo <- y ~ x1 + (1 | g)
} else {
  d <- data.frame(x = stats::rnorm(n), g = factor(sample(seq_len(ng), n, TRUE)))
  d$y <- 0.3 + 0.4 * d$x + stats::rnorm(n)
  d$y <- d$y - 0.5 * stats::ave(d$y - 0.4 * d$x, d$g)
  fo <- y ~ x + (1 | g)
}
fit <- suppressWarnings(suppressMessages(frm(fo, data = d, REML = TRUE)))
s <- suppressWarnings(frmtmb:::sdr_of(fit))
h <- fit$cache$hessian_fixed
cat("lost:", paste(names(s$se_lost), s$se_lost), " hessian_fixed:",
    !is.null(h), " exact:", isTRUE(h$exact), "\n")
if (is.matrix(h$H) && is.matrix(h$E)) {
  ne <- apply(abs(h$E), 1, max)
  cat("diag:", format(diag(h$H), digits = 4), "\ndiag/noise:",
      format(abs(diag(h$H)) / ne, digits = 4), " noise/big:",
      format(ne / max(abs(diag(h$H))), digits = 4), "\n")
  k <- 0L
  f0 <- fit$obj$fn
  fit$obj$fn <- function(x) { k <<- k + 1L; f0(x) }
  t <- system.time(r <- frmtmb:::se_axis_remeasure(fit, h$H, h$E))
  one <- system.time(f0(fit$opt$par))[["elapsed"]]
  cat(sprintf(paste("RESULT %s n %d ng %d: se_axis_remeasure changed %s,",
                    "objective evals %d, %.3f s (one evaluation %.4f s)\n"),
              a[1], n, ng, !is.null(r), k, t[["elapsed"]], one))
}
