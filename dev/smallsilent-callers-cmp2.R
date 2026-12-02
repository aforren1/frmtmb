# Lane smallsilent, item 6062, second form of the fix: the GEV and
# Frechet read ad_min_far() and ad_max_far() at three sites, and
# ad_min()/ad_max() are unchanged. Every family whose slots reach the
# helpers (dev/smallsilent-callers.R), on the tape, with the three
# sites bound to the old form and to the new one, in ONE process (the
# binding of ad_min_far/ad_max_far is swapped): value, gradient and
# Hessian per row, bitwise. Where they differ, the old form is replayed
# on doubles at that row with a probe that records whether any of its
# calls was inexact. A row whose tape differs while every old call was
# exact is a VIOLATION.
#   Rscript dev/smallsilent-callers-cmp2.R
.libPaths(c("C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(RTMB); library(frmtmb)})
cat("lib", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
new_min <- get("ad_min_far", ns)
new_max <- get("ad_max_far", ns)
stopifnot(grepl("1e-100", paste(deparse(new_min), collapse = "")),
          !grepl("1e-100", paste(deparse(get("ad_min", ns)), collapse = "")))
old_pos <- function(u) 0.5 * (u + abs(u))
old_min <- function(x, m) x - old_pos(x - m)
old_max <- function(x, m) x + old_pos(m - x)
probe <- new.env()
probe$inexact <- FALSE
note <- function(v, ex) {
  if (inherits(v, "advector")) return(invisible())
  bad <- !((v == ex) | (is.na(v) & is.na(ex)))
  if (any(bad, na.rm = TRUE)) probe$inexact <- TRUE
}
probe_min <- function(x, m) {
  v <- old_min(x, m)
  note(v, pmin(x, m))
  v
}
probe_max <- function(x, m) {
  v <- old_max(x, m)
  note(v, pmax(x, m))
  v
}
use <- function(mn, mx) {
  utils::assignInNamespace("ad_min_far", mn, "frmtmb")
  utils::assignInNamespace("ad_max_far", mx, "frmtmb")
}
real <- c(-1e19, -1e3, -50, -5, -1, -0.3, 0, 0.3, 1, 2.5, 7, 40, 1e3, 1e17)
pos <- c(1e-8, 1e-3, 0.1, 0.5, 1, 2, 5, 20, 100, 1e4, 1e17)
unit <- c(1e-10, 1e-4, 0.01, 0.2, 0.5, 0.8, 0.99, 1 - 1e-6)
count <- c(0, 1, 2, 3, 5, 10, 30, 100, 1000)
fams <- list(
  asym_laplace = real, bernoulli = c(0, 1), beta = unit,
  binomial = c(0, 1, 5, 10, 19, 20), com_poisson = count[count <= 100],
  discrete_weibull = count, exgaussian = real, frechet = pos,
  Gamma = pos, gen_extreme_value = real, geometric = count,
  hurdle_gamma = c(0, pos), hurdle_negbinomial = count,
  hurdle_poisson = count, negbinomial = count, negbinomial2 = count,
  poisson = count, skew_normal = real, student = real,
  von_mises = c(-3.1, -2, -0.5, 0, 0.4, 1.5, 3), xbeta = unit,
  zero_inflated_asym_laplace = real, zero_inflated_beta = c(0, unit),
  zero_inflated_binomial = c(0, 1, 5, 10, 19, 20),
  zero_inflated_negbinomial = count, zero_inflated_poisson = count,
  quantile_elf = real)
etas <- list(c(0, 0, 0, 0, 0), c(0.7, 0.7, 0.7, 0.7, 0.7),
             c(-1.3, 2, -0.4, 1.1, -2.2), c(3, -1.5, 0.2, -0.8, 0.5))
ev <- function(f, slot, y, eta, aterms) {
  dp <- f$dpars
  mk <- function(p) {
    out <- list()
    for (k in seq_along(dp)) {
      out[[dp[k]]] <- f$links[[dp[k]]]$linkinv(p[k])
      out[[paste0(".eta_", dp[k])]] <- p[k]
    }
    out
  }
  p0 <- eta[seq_along(dp)]
  tp <- RTMB::MakeTape(function(p) f[[slot]](y, mk(p), aterms), p0)
  list(v = tp(p0), g = as.vector(tp$jacobian(p0)),
       h = as.vector(tp$jacfun()$jacobian(p0)), dbl = function() {
         f[[slot]](y, mk(p0), aterms)
       })
}
tot <- data.frame()
viol <- NULL
for (nm in names(fams)) {
  f <- tryCatch(frmtmb:::as_frmtmb_family(nm), error = function(e) NULL)
  if (is.null(f)) {
    cat("SKIP", nm, "(no constructor)\n")
    next
  }
  aterms <- if (grepl("binomial", nm) && !grepl("negbinomial", nm))
    list(trials = 20) else list()
  for (slot in c("lpdf", "cdf", "lccdf")) {
    if (is.null(f[[slot]])) next
    n <- 0
    same <- 0
    diff_inexact <- 0
    diff_exact <- 0
    errs <- 0
    for (eta in etas) for (y in fams[[nm]]) {
      use(old_min, old_max)
      o <- tryCatch(ev(f, slot, y, eta, aterms), error = function(e) NULL)
      use(new_min, new_max)
      w <- tryCatch(ev(f, slot, y, eta, aterms), error = function(e) NULL)
      if (is.null(o) || is.null(w)) {
        errs <- errs + 1
        next
      }
      n <- n + 1
      if (identical(o$v, w$v) && identical(o$g, w$g) && identical(o$h, w$h)) {
        same <- same + 1
        next
      }
      use(probe_min, probe_max)
      probe$inexact <- FALSE
      invisible(suppressWarnings(o$dbl()))
      use(new_min, new_max)
      if (probe$inexact) {
        diff_inexact <- diff_inexact + 1
      } else {
        diff_exact <- diff_exact + 1
        # ulps of each entry, and of the Hessian against its largest entry
        ulps <- function(a, b) {
          s <- pmax(abs(a), abs(b))
          d <- abs(a - b)
          ifelse(d == 0, 0, d / pmax(s * .Machine$double.eps, 2^-1074))
        }
        hn <- max(abs(o$h - w$h)) /
          max(max(abs(o$h)) * .Machine$double.eps, 2^-1074)
        rec <- data.frame(family = nm, slot = slot, y = y,
          value_same = identical(o$v, w$v), g_ulps = max(ulps(o$g, w$g)),
          h_norm_ulps = hn)
        viol <- rbind(viol, rec)
      }
    }
    tot <- rbind(tot, data.frame(family = nm, slot = slot, rows = n,
                                 same = same, diff_old_inexact = diff_inexact,
                                 diff_old_exact = diff_exact, errors = errs))
  }
}
use(new_min, new_max)
print(tot, row.names = FALSE)
cat(sprintf("TOTAL rows %d same %d diff_old_inexact %d diff_old_exact %d errors %d\n",
            sum(tot$rows), sum(tot$same), sum(tot$diff_old_inexact),
            sum(tot$diff_old_exact), sum(tot$errors)))
if (length(viol)) {
  cat("\nrows that differ where every old call was exact\n")
  print(viol, row.names = FALSE)
  cat(sprintf(paste("OLDEXACT_DIFF rows %d value_same %d max g ulps %.3g",
                    "max Hessian ulps of its largest entry %.3g\n"),
              nrow(viol), sum(viol$value_same), max(viol$g_ulps),
              max(viol$h_norm_ulps)))
}
cat("\ndone\n")
