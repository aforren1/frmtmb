# Positive control for the sweep: is nl_fit_off_saddle()'s restart loop
# really off, is the start check really off, and what then finds the
# maximum? Rscript dev/prune-control.R <lib>
.libPaths(c(commandArgs(TRUE)[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
source("dev/prune-lib.R")
ns <- asNamespace("frmtmb")
put <- function(p, f) { unlockBinding(p, ns); assign(p, f, ns); lockBinding(p, ns) }
n_round <- 0L; n_starts <- 0L
cnt <- function(p, e) { f <- get(p, ns); body(f) <- bquote({ .(e)(); .(body(f)) }); put(p, f) }
cnt("nl_restart_round", function() n_round <<- n_round + 1L)
cnt("cert_starts_points", function() n_starts <<- n_starts + 1L)
o1 <- get("nl_fit_off_saddle", ns); o2 <- get("nl_sign_probe", ns)
f1 <- o1; body(f1) <- pr_off$nl_fit_off_saddle
f2 <- o2; body(f2) <- quote(NULL)
one <- function(fam, seed, n, starts) {
  set.seed(1000 * seed + n)
  x <- round(rnorm(n), 3); e <- 1.5 * exp(0.6 * x)
  y <- if (fam == "gaussian") e + rnorm(n) else as.integer(cut(e + rlogis(n), c(-Inf, 0.5, 1.5, 3, Inf)))
  for (arm in c("on", "loop off", "probe off", "both off")) {
    put("nl_fit_off_saddle", if (arm %in% c("loop off", "both off")) f1 else o1)
    put("nl_sign_probe", if (arm %in% c("probe off", "both off")) f2 else o2)
    n_round <<- 0L; n_starts <<- 0L; w <- character(0)
    t0 <- proc.time()[[3]]
    f <- withCallingHandlers(frm(bf(y ~ b1 * exp(b2 * x), b1 + b2 ~ 1, nl = TRUE), data = data.frame(x, y),
      family = get(fam, ns)(), control = frmtmb_control(starts = starts)),
      warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
      message = function(c) invokeRestart("muffleMessage"))
    cat(sprintf("%-10s seed %d n %d starts %2d %-9s ll %.4f rounds %d startcheck %d sec %.2f %s\n", fam, seed, n,
      starts, arm, as.numeric(logLik(f)), n_round, n_starts, proc.time()[[3]] - t0, paste(unique(w), collapse = ";")))
  }
}
for (s in c(0, 16)) for (fam in c("cumulative", "acat", "sratio")) for (k in 1:3) one(fam, k, 80, s)
