# Lane cumse, fix round 1, F2: on the review's degree-7 cumulative REML
# fit, the package's lost direction (sdr$se_null), its held covariance
# (cov_fixed_prop) and the curvature joint_cov_marginal_add() measures
# along it, per seed.
#   Rscript dev/cumse-f2null.R <seeds>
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
  s <- frmtmb:::sdr_of(fit)
  cat(sprintf("seed %d: par %s; lost [%s]\n", seed,
              paste(names(fit$opt$par), collapse = ","),
              paste(names(s$se_lost), s$se_lost, collapse = ",")))
  cat("  se_null:", format(s$se_null, digits = 4), "\n")
  cat("  cov_fixed_prop:", format(s$cov_fixed_prop, digits = 5), "\n")
  ma <- frmtmb:::joint_cov_marginal(fit, s, s$cov_fixed_prop)$Vf
  cat("  marginal Vf:", if (is.null(ma)) "NULL" else
        format(ma, digits = 5), "\n")
}
