# Lane cumse, fix round 1, F2: the curvature of the package's REML
# objective along the lost first threshold of the review's degree-7
# cumulative fit (dev/reviews/cumse-review-cum7.R design), by symmetric
# second differences of fit$obj$fn at steps s = 4^k, against the RTMB
# reference's smallest outer Hessian eigenvalue (1.31e-9 at seed 1,
# 1.67e-9 at 2, 1.68e-9 at 3; dev/reviews/cumse-review-cum7c-lane.txt).
#   Rscript dev/cumse-f2curv.R <seeds>
seeds <- eval(parse(text = commandArgs(trailingOnly = TRUE)[1]))
.libPaths(c("C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
deg <- 7L
for (seed in seeds) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
  xs <- paste0("x", 1:deg)
  u <- stats::rnorm(ng, 0, 0.5)[d$g]
  us <- stats::rnorm(ng, 0, 0.5)[d$g]
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n),
                     c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")),
                 ordered = TRUE)
  fo <- stats::as.formula(paste("yc ~", paste(xs, collapse = " + "),
                                "+ (1 | g)"))
  fit <- suppressWarnings(suppressMessages(
    frm(fo, data = d, family = cumulative(), REML = TRUE)))
  p <- fit$opt$par
  ia <- which(names(p) == "tau_raw")[1]
  e <- numeric(length(p)); e[ia] <- 1
  fn <- function(x) fit$obj$fn(x)
  f0 <- fn(p)
  cat(sprintf("seed %d: lost [%s]; objective %.10g\n", seed,
              paste(names(frmtmb:::sdr_of(fit)$se_lost), collapse = ","), f0))
  for (k in 0:7) {
    s <- 4^k
    c2 <- (fn(p + s * e) + fn(p - s * e) - 2 * f0) / s^2
    c1 <- (fn(p + s / 2 * e) + fn(p - s / 2 * e) - 2 * f0) / (s / 2)^2
    cat(sprintf("  step %7g: curvature %.4e (half step %.4e)\n", s, c2, c1))
  }
  invisible(fn(p))
}
