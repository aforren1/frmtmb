# Review of lane quadanchor: item 5259 refit, base (rellib-r23) and lane.
#   Rscript quadanchor-review-repro.R <lib|base> <case> <ks> <out.rds>
# Per fit: reported logLik, par, code, message, warnings, time; on the
# lane arm also every escape_pullback() call (its return) and the
# quad_settle record, so a pullback whose code 1 a later stage replaced
# can be seen. The exact values are computed by
# quadanchor-review-exact.R from the saved pars.
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
case <- a[2]
ks <- eval(parse(text = a[3]))
out_file <- a[4]
cat("lib:", dirname(find.package("frmtmb")), "\n")
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
make <- function(case) {
  if (case == "symsmall") {
    set.seed(1001)
    d <- data.frame(x = rnorm(60), g = factor(rep(1:15, each = 4)))
    d$y <- 0.5 * d$x + rnorm(15, 0, 0.8)[d$g] + rnorm(60)
    list(d = d, fo = bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1))
  } else if (case == "weak") {
    set.seed(1004)
    stats::rnorm(60 + 15 + 60)
    d <- data.frame(x = rnorm(50), g = factor(rep(1:10, each = 5)))
    d$y <- 0.5 * d$x + rnorm(10, 0, 1.5)[d$g] + sn(50, 1.5)
    list(d = d, fo = bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1))
  }
}
m <- make(case)
pb_log <- list()
if (a[1] == "lib") {
  ns <- asNamespace("frmtmb")
  orig <- get("escape_pullback", ns)
  unlockBinding("escape_pullback", ns)
  assign("escape_pullback", function(path, score) {
    r <- orig(path, score)
    pb_log[[length(pb_log) + 1L]] <<- list(n = length(path),
      ret = if (is.null(r)) NULL else r[c("par", "f", "value")])
    r
  }, ns)
}
res <- list()
for (k in ks) {
  d <- m$d
  d$y <- d$y * (1 + 2e-15 * k)
  w <- character()
  pb_log <- list()
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(
    frm(m$fo, family = skew_normal(), data = d, quadrature = TRUE,
        start = list(betad = c(0, 0))),
    warning = function(x) {
      w <<- c(w, paste0(class(x)[1], ": ", conditionMessage(x)))
      invokeRestart("muffleWarning")
    },
    message = function(x) invokeRestart("muffleMessage"))
  tm <- proc.time()[["elapsed"]] - t0
  ll <- as.numeric(logLik(f))
  r <- list(k = k, ll = ll, par = f$opt$par, objective = f$opt$objective,
            code = f$opt$convergence, msg = f$opt$message, warn = w,
            time = tm, settle = f$opt$quad_settle,
            unanch = f$opt$quad_unanchored,
            esc = f$opt$stationary_escape, pullbacks = pb_log)
  res[[length(res) + 1L]] <- r
  cat(sprintf("FIT %s k %d ll %.8f alpha %.6g code %d nwarn %d npb %d time %.1f\n",
              case, k, ll, f$opt$par[[length(f$opt$par) - 1L]],
              r$code, length(w), length(pb_log), tm))
  cat("  msg:", r$msg, "\n")
  for (x in w) cat("  WARN", substr(x, 1, 150), "\n")
  for (p in pb_log) {
    cat("  PULLBACK n", p$n, "ret",
        if (is.null(p$ret)) "NULL" else
          sprintf("value %.6f f %.6f", p$ret$value, p$ret$f), "\n")
  }
  if (!is.null(r$settle)) cat("  settle:", format(r$settle, digits = 4), "\n")
  saveRDS(list(case = case, data = m$d, res = res), out_file)
}
cat("END\n")
