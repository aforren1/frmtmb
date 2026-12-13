# Review of the flat fix, V1 to V3, the "se" route: the alias with a third
# term at sd 0 (probe6) on data seeds 7 to 40, ML and REML. The SE check
# goes to tier 3 there, and its own spectrum (one-step differences) can
# read an alias higher than the flat test. CLEARED as in probe9.
#
#
#   Rscript dev/rel089-flatfix/review/probe10.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
old <- new.env(parent = ns)
sys.source("dev/rel089-flatfix/cert-flat-before.R", envir = old)
source("dev/fitcorpus/lib.R")
q <- function(x) suppressWarnings(suppressMessages(x))
cs <- fc_load_cases("d-nl-ridge-weakprior")[[1]]
form <- bf(y ~ c0 + exp(a)^k, c0 ~ 1 + x, a ~ 1 + (1 | g), k ~ 1, nl = TRUE)
pr <- set_prior("normal(0.5, 1000)", nlpar = "k")
fit_kt <- function(d, kt) {
  opt <- function(par, fn, gr, lower, upper, control) {
    o <- stats::nlminb(par, fn, gr, control = list(iter.max = 1000,
                                                   eval.max = 2000))
    p <- o$par
    ia <- 3L; ik <- 4L; it <- length(p)
    s <- p[ik] / kt
    p[ia] <- p[ia] * s; p[ik] <- kt; p[it] <- p[it] + log(abs(s))
    list(par = p, objective = fn(p), convergence = 0L,
         message = "relative convergence (4)")
  }
  f0 <- q(frm(form, data = d, prior = pr,
              control = frmtmb_control(optimizer = opt, restarts = 0)))
  est <- f0$estimates[c("beta", "betad", "theta")]
  frm(form, data = d, prior = pr, start = est,
      control = frmtmb_control(restarts = 0))
}
alias_data <- function(seed) {
  set.seed(seed)
  n <- 300L
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:30, length.out = n)))
  d$g2 <- factor(paste0("h", as.integer(d$g)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(30L, 0, 0.7)[d$g] +
    stats::rnorm(n, 0, 0.5)
  d
}
rows <- list()
row <- function(lab, cap) {
  fit <- cap$value
  if (!inherits(fit, "frmtmb_fit")) { cat(lab, "ERROR\n"); return(invisible()) }
  p <- fit$opt$par
  H <- ns$cert_flat_hessian(fit$obj, p)$H
  free <- setdiff(seq_along(p), ns$cert_flat_explained(fit))
  rh <- if (length(free)) ns$cert_flat_read(H[free, free, drop = FALSE]) else list(run = FALSE, ratio = NA, flat = FALSE)
  rf <- ns$cert_flat_read(H)
  ro <- tryCatch(old$cert_flat_check(fit), error = function(e) list(flat = NA, ratio = NA))
  fl <- fit$cert$evidence$flat
  lv <- fit$cert$level
  mark <- if (isTRUE(rh$flat) && lv %in% c("certified", "edge")) "CLEARED" else ""
  an <- fit$cache$se_fit_an
  r <- data.frame(lab = lab, se_ev = if (length(an$ev)) signif(min(an$ev) / max(abs(an$ev)), 3) else NA, level = lv, reasons = paste(names(fit$cert$reasons), collapse = ";"),
                  coords = fl$coords %||% NA, ratio = signif(fl$ratio, 3),
                  nat_held = signif(rh$ratio, 3), nat_held_flat = isTRUE(rh$flat),
                  nat_full = signif(rf$ratio, 3), old_flat = ro$flat,
                  tier = fit$cache$se_fit_an$tier %||% NA, warn = length(cap$wmsg),
                  mark = mark)
  rows[[length(rows) + 1L]] <<- r
  cat(paste(r, collapse = " | "), "\n")
}
for (reml in c(FALSE, TRUE)) {
  for (seed in 7:40) {
    d <- alias_data(seed)
    set.seed(100 + seed)
    d$h <- factor(sample(12L, nrow(d), TRUE))
    row(sprintf("alias+h seed %d %s", seed, if (reml) "REML" else "ML"),
        fc_capture(frm(y ~ x + (1 | g) + (1 | g2) + (1 | h), data = d, REML = reml)))
  }
}
T <- do.call(rbind, rows)
fc_write_tsv(T, "dev/rel089-flatfix/review/out/v3/probe10.tsv")
cat("\nfits", nrow(T), " natural (held) flat", sum(T$nat_held_flat),
    " CLEARED", sum(T$mark == "CLEARED"), "\n")
print(table(level = T$level, coords = T$coords, nat_held_flat = T$nat_held_flat))
cat("PROBE10 DONE\n")
