# Short check 3 of lane quadanchor: hunt for a restart end that gains on
# the stall, so it is not rescanned, but that its rule misreads, left
# silent. Skew normals with (1 | g) started at alpha's stall, on two
# layouts; per fit the reported value, the exact one at the estimate
# (quadanchor-review-exact.R, method B; only where |alpha| > 30, where a
# rule can misread), the escape record and every warning class.
#   Rscript quadanchor-short3-gain.R <layout> <alphas> <seeds> <out.rds>
# layout: weak (10 groups of 5, sd 1.5) or sym (15 groups of 4, sd 0.8)
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
src <- readLines("quadanchor-review-exact.R")
eval(parse(text = src[seq_len(grep("^if \\(mode == \"fits\"\\)", src) - 1L)]
           [-(1:grep("^mode <- ", src))]))
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
lay <- a[1]
alphas <- eval(parse(text = a[2]))
seeds <- eval(parse(text = a[3]))
fo <- bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1)
out <- list()
for (al in alphas) for (s in seeds) {
  if (lay == "weak") {
    set.seed(9000 + 100 * al + s)
    d <- data.frame(x = stats::rnorm(50), g = factor(rep(1:10, each = 5)))
    d$y <- 0.5 * d$x + stats::rnorm(10, 0, 1.5)[d$g] + sn(50, al)
  } else {
    set.seed(5000 + 100 * al + s)
    d <- data.frame(x = stats::rnorm(60), g = factor(rep(1:15, each = 4)))
    d$y <- 0.5 * d$x + stats::rnorm(15, 0, 0.8)[d$g] + sn(60, al)
  }
  w <- character()
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(
    frm(fo, family = skew_normal(), data = d, quadrature = TRUE,
        start = list(betad = c(0, 0))),
    warning = function(x) {
      w <<- c(w, class(x)[1])
      invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage"))
  tm <- proc.time()[["elapsed"]] - t0
  p <- f$opt$par
  alp <- p[[length(p) - 1L]]
  ll <- as.numeric(logLik(f))
  ex <- if (abs(alp) > 30) exact(p, d, "B") else NA_real_
  esc <- f$opt$stationary_escape
  g <- function(nm) if (nm %in% names(esc)) format(esc[[nm]]) else "-"
  silent <- !length(w)
  flag <- if (is.finite(ex) && abs(ll - ex) > 1e-3) {
    if (silent) "SILENT-WRONG" else "wrong-warned"
  } else ""
  cat(sprintf(paste0("GAIN %s alpha_true %g seed %d alpha %.5g ll %.6f",
                     " exact %.6f diff %.2e code %d pulled %s kept %s",
                     " rescanned %s time %.1f warn %s %s\n"),
              lay, al, s, alp, ll, ex, ll - ex, f$opt$convergence,
              g("pulled"), g("kept_pulled"), g("rescanned"), tm,
              if (silent) "none" else paste(unique(w), collapse = ","),
              flag))
  out[[length(out) + 1L]] <- list(lay = lay, al = al, s = s, par = p,
                                  ll = ll, ex = ex, w = w, esc = esc,
                                  time = tm)
  saveRDS(out, a[4])
}
cat("END\n")
