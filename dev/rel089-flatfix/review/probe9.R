# Review of the flat fix, V1 to V3: on the ridge and alias constructions
# of probe6, probe7 and probe8, every fit's level and flat evidence
# beside the natural reading (the explained parameters held, as the test
# holds them; and the whole Hessian) and the before-fix function. A row
# is marked CLEARED when the natural reading (held) is flat and the
# level is "certified" or "edge".
#   Rscript dev/rel089-flatfix/review/probe9.R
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
  r <- data.frame(lab = lab, level = lv, reasons = paste(names(fit$cert$reasons), collapse = ";"),
                  coords = fl$coords %||% NA, ratio = signif(fl$ratio, 3),
                  nat_held = signif(rh$ratio, 3), nat_held_flat = isTRUE(rh$flat),
                  nat_full = signif(rf$ratio, 3), old_flat = ro$flat,
                  tier = fit$cache$se_fit_an$tier %||% NA, warn = length(cap$wmsg),
                  mark = mark)
  rows[[length(rows) + 1L]] <<- r
  cat(paste(r, collapse = " | "), "\n")
}
cat("## corpus draws 2 and 17\n")
for (k in c(2, 17)) row(paste("corpus draw", k), fc_capture(cs$fit(fc_draw_data(cs, k))))
cat("## ridge, data seed x kt x ulp draw\n")
for (seed in c(77, 78, 79, 81)) {
  d0 <- cs$data(seed)
  for (kt in c(20, 40, 160)) {
    for (k in 0:4) {
      row(sprintf("ridge seed %d kt %d k %d", seed, kt, k), fc_capture(fit_kt(cs$ulp(d0, k), kt)))
    }
  }
}
cat("## probe6: alias with a third term at sd 0\n")
for (reml in c(TRUE, FALSE)) {
  for (seed in 1:6) {
    d <- alias_data(seed)
    set.seed(100 + seed)
    d$h <- factor(sample(12L, nrow(d), TRUE))
    row(sprintf("alias+h seed %d %s", seed, if (reml) "REML" else "ML"),
        fc_capture(frm(y ~ x + (1 | g) + (1 | g2) + (1 | h), data = d, REML = reml)))
  }
}
T <- do.call(rbind, rows)
fc_write_tsv(T, "dev/rel089-flatfix/review/out/v3/probe9.tsv")
cat("\nfits", nrow(T), " natural (held) flat", sum(T$nat_held_flat),
    " CLEARED", sum(T$mark == "CLEARED"), "\n")
print(table(level = T$level, nat_held_flat = T$nat_held_flat))
cat("certified/edge with the whole-Hessian reading flat:", sum(T$level %in% c("certified", "edge") &
    !is.na(T$nat_full) & T$nat_full >= -1e-6 & T$nat_full < 1e-6), "\n")
cat("PROBE9 DONE\n")
