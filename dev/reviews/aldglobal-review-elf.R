# Review of lane aldglobal, item 4: elf_laplace_scan(). (1) a bound on
# the group sd that holds the fit (the fit is the box's maximum): does the
# scan read points outside the box and warn? (2) cost at 1000 and 5000
# rows with several group terms, lane against base. (3) bootstrap cost.
#   Rscript dev/reviews/aldglobal-review-elf.R <lane|base> <parts>
a <- commandArgs(TRUE)
lib_arg <- a[1]
parts <- strsplit(if (length(a) > 1) a[2] else "1,2,3", ",")[[1]]
source("dev/reviews/aldglobal-review-common.R")

cls <- function(r) paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")

if ("1" %in% parts) {
  set.seed(20261114)
  n <- 80
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(n / 4),
                                                      each = 4)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(n / 4, 0, 1.5)[as.integer(d$g)] +
    stats::rnorm(n)
  for (h in c(1, 0.5)) {
    fo <- bf(y ~ x + (1 | g), quantile = 0.5)
    r0 <- cap(frm(fo, family = quantile_elf(smoothing = h), data = d))
    f0 <- r0$v
    sd0 <- exp(f0$opt$par[names(f0$opt$par) == "theta"][1])
    cat(sprintf("smoothing %g free: code %d sd %.4f ll %.6f | %s\n", h,
                f0$opt$convergence, sd0, as.numeric(logLik(f0)), cls(r0)))
    for (ubf in c(0.3, 0.6)) {
      r1 <- cap(frm(fo, family = quantile_elf(smoothing = h), data = d,
                    prior = set_prior("", class = "sd", ub = ubf * sd0)))
      f1 <- r1$v
      if (inherits(f1, "error")) {
        cat("  ERROR", conditionMessage(f1), "\n"); next
      }
      sd1 <- exp(f1$opt$par[names(f1$opt$par) == "theta"][1])
      cat(sprintf(paste0("  ub = %.2f x sd: code %d sd %.4f (ub %.4f) ll ",
                         "%.6f | %s\n"), ubf, f1$opt$convergence, sd1,
                  ubf * sd0, as.numeric(logLik(f1)), cls(r1)))
      for (m in r1$wm[r1$wc == "frmtmb_laplace_sawtooth"]) {
        cat("   W:", substr(gsub("[[:space:]]+", " ", m), 1, 200), "\n")
      }
    }
    r2 <- cap(frm(fo, family = quantile_elf(smoothing = h), data = d,
                  prior = set_prior("", class = "sd", lb = 2 * sd0)))
    f2 <- r2$v
    if (!inherits(f2, "error")) {
      cat(sprintf("  lb = 2 x sd: code %d ll %.6f | %s\n",
                  f2$opt$convergence, as.numeric(logLik(f2)), cls(r2)))
    } else cat("  lb ERROR", conditionMessage(f2), "\n")
  }
}

if ("2" %in% parts) {
  for (n in c(1000, 5000)) {
    set.seed(31000 + n)
    d <- data.frame(x = stats::rnorm(n),
                    g1 = factor(sample(seq_len(n / 10), n, TRUE)),
                    g2 = factor(sample(seq_len(40), n, TRUE)))
    d$y <- 1 + 0.5 * d$x + stats::rnorm(n / 10, 0, 0.7)[as.integer(d$g1)] +
      stats::rnorm(40, 0, 0.5)[as.integer(d$g2)] + stats::rnorm(n)
    for (fo in list(bf(y ~ x + (1 | g1), quantile = 0.5),
                    bf(y ~ x + (1 | g1) + (1 | g2), quantile = 0.5),
                    bf(y ~ x + (1 + x | g1) + (1 | g2), quantile = 0.5))) {
      for (h in c(0.25, 1)) {
        t0 <- proc.time()[["elapsed"]]
        r <- cap(frm(fo, family = quantile_elf(smoothing = h), data = d))
        tf <- proc.time()[["elapsed"]] - t0
        cat(sprintf("n %d %-34s h %.2f time %.2f s code %s | %s\n", n,
                    deparse(fo$formula), h, tf,
                    if (inherits(r$v, "error")) "ERR" else r$v$opt$convergence,
                    cls(r)))
      }
    }
  }
}

if ("3" %in% parts) {
  set.seed(20261114)
  n <- 100
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(n / 4),
                                                      each = 4)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(n / 4, 0, 0.7)[as.integer(d$g)] +
    stats::rnorm(n)
  f <- suppressWarnings(frm(bf(y ~ x + (1 | g), quantile = 0.5),
                            family = quantile_elf(smoothing = 0.5), data = d))
  t0 <- proc.time()[["elapsed"]]
  b <- suppressWarnings(frm_bootstrap(f, nsim = 40, seed = 1))
  cat(sprintf("bootstrap quantile_elf (1|g) nsim 40: %.2f s\n",
              proc.time()[["elapsed"]] - t0))
  set.seed(4001)
  n <- 1000
  d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
  d$y <- 1 + 0.5 * d$x + exp(0.4 * d$z) * stats::rnorm(n)
  f <- suppressWarnings(frm(bf(y ~ x, sigma ~ z), family = asym_laplace(),
                            data = d))
  t0 <- proc.time()[["elapsed"]]
  b <- suppressWarnings(frm_bootstrap(f, nsim = 20, seed = 1))
  cat(sprintf("bootstrap asym_laplace sigma ~ z, 1000 rows, nsim 20: %.2f s\n",
              proc.time()[["elapsed"]] - t0))
}
cat("DONE\n")
