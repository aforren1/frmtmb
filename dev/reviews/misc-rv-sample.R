# Review of lane misc: frmtmb.sample on a mixture(refcat = NA) fit, whose
# slope shift has brms's flat prior (an improper posterior, as in brms).
# Usage: Rscript misc-rv-sample.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(frmtmb); library(frmtmb.sample)})
sink(out)
cat("frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "frmtmb.sample", as.character(packageVersion("frmtmb.sample")),
    "brms", as.character(packageVersion("brms")), "\n")
set.seed(1450)
n <- 400
x <- rnorm(n)
cls <- rbinom(n, 1, plogis(-0.3 + 0.8 * x))
d <- data.frame(x = x, y = ifelse(cls == 1, rnorm(n, 4, 1), rnorm(n, 0, 1)))
ws <- character()
hw <- function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") }
f <- withCallingHandlers(frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x),
                             family = mixture(gaussian(), gaussian(), refcat = NA), data = d),
                         warning = hw)
t0 <- proc.time()
s <- tryCatch(withCallingHandlers(frm_sample(f, chains = 2, iter = 1000, seed = 1, refresh = 0),
                                  warning = hw),
              error = function(e) e)
cat("sample time", format((proc.time() - t0)[3], digits = 4), "s\n")
cat("warnings (fit + sample):\n")
for (m in ws) cat("   ", substr(m, 1, 250), "\n")
if (inherits(s, "error")) {
  cat("ERROR:", conditionMessage(s), "\n")
} else {
  print(brms::prior_summary(s))
  m <- as.matrix(s)
  cn <- grep("theta", colnames(m), value = TRUE)
  cat("columns:", cn, "\n")
  for (c in cn) cat(c, "mean", format(mean(m[, c]), digits = 4), "sd", format(sd(m[, c]), digits = 4),
                    "range", format(range(m[, c]), digits = 4), "\n")
  sl <- m[, "b_theta1_x"] + m[, "b_theta2_x"]
  cat("slope sum (flat direction): range", format(range(sl), digits = 4), "\n")
  di <- m[, "b_theta2_x"] - m[, "b_theta1_x"]
  cat("slope difference (identified): mean", format(mean(di), digits = 4), "sd", format(sd(di), digits = 4), "\n")
  e <- tryCatch(fitted(s, newdata = data.frame(x = c(-1, 0, 1))), error = function(e) e)
  if (inherits(e, "error")) cat("fitted ERROR:", conditionMessage(e), "\n") else print(e)
  ep <- tryCatch(fitted(s, newdata = data.frame(x = c(-1, 0, 1)), dpar = "theta1"), error = function(e) e)
  if (inherits(ep, "error")) cat("fitted theta1 ERROR:", conditionMessage(ep), "\n") else print(ep)
  ll <- tryCatch(log_lik(s), error = function(e) e)
  if (inherits(ll, "error")) cat("log_lik ERROR:", conditionMessage(ll), "\n") else
    cat("log_lik: any non-finite", any(!is.finite(ll)), "dim", dim(ll), "\n")
  rh <- tryCatch(brms::rhat(s), error = function(e) NULL)
  if (!is.null(rh)) cat("max rhat", format(max(rh, na.rm = TRUE), digits = 4), "\n")
}
cat("DONE\n")
sink()
