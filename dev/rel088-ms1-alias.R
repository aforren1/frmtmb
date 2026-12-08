# Merge step 1 of the 0.88.0 consolidation: an exact alias of two group
# terms (g2 a relabeled g) on a centered random slope (x = 2000 + 3 z),
# which the multi-start fit holds in the sparse joint covariance
# (jcs_center_wanted()), against the same model with autoscale = FALSE,
# which keeps the dense route. A prediction through one of the two terms
# must have no SE (NaN, one frmtmb_se_lost_prediction warning); through
# both, a finite SE. Also: the alias columns from the natural precision
# against those from the sparse route's own solve.
#   Rscript dev/rel088-ms1-alias.R <lib> [seeds]
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(strsplit(args[1], ";")[[1]], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
seeds <- if (length(args) > 1) eval(parse(text = args[2])) else 1:4
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), " frmtmb",
    format(packageVersion("frmtmb")), " brms",
    format(packageVersion("brms")), " mice", format(packageVersion("mice")),
    "\n")
ns <- asNamespace("frmtmb")
dat <- function(seed) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
    stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, g2 = factor(paste0("h", as.integer(g))),
             x = 2000 + 3 * z, y = eta + stats::rnorm(300))
}
lost <- function(expr) {
  n <- 0L
  w <- character(0)
  val <- withCallingHandlers(expr,
    frmtmb_se_lost_prediction = function(c) {
      n <<- n + 1L
      invokeRestart("muffleWarning")
    },
    warning = function(c) {
      w <<- c(w, conditionMessage(c))
      invokeRestart("muffleWarning")
    })
  list(value = val, n = n, other = w)
}
quiet_fit <- function(expr) {
  w <- character(0)
  fit <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1])
    invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage"))
  list(fit = fit, w = w)
}
fm <- y ~ 1 + (1 + x | g) + (1 + x | g2)
for (seed in seeds) {
  d <- dat(seed)
  nd <- d[c(1, 16, 31, 46), ]
  for (arm in c("default", "autoscale_off")) {
    ctl <- if (arm == "default") frmtmb_control() else
      frmtmb_control(autoscale = FALSE)
    t0 <- proc.time()[[3]]
    q <- quiet_fit(frm(fm, data = d, control = ctl))
    f <- q$fit
    cw <- tryCatch(ns$jcs_center_wanted(f), error = function(e) NA)
    jc <- ns$get_joint_cov(f)
    one <- lost(fitted(f, newdata = nd, re_formula = ~ (1 + x | g)))
    both <- lost(fitted(f, newdata = nd))
    cat(sprintf(
      "seed %d %-13s center %-5s V %-16s null %d logLik %.6f t %.1f fitwarn [%s]\n",
      seed, arm, cw, class(jc$V)[1], NCOL(jc$null), as.numeric(logLik(f)),
      proc.time()[[3]] - t0, paste(unique(q$w), collapse = ",")))
    cat(sprintf("  one-term SE: %s  lost-warn %d other [%s]\n",
                paste(format(one$value[, "Est.Error"], digits = 5),
                      collapse = " "), one$n,
                paste(unique(one$other), collapse = " | ")))
    cat(sprintf("  both-term SE: %s  lost-warn %d other [%s]\n",
                paste(format(both$value[, "Est.Error"], digits = 5),
                      collapse = " "), both$n,
                paste(unique(both$other), collapse = " | ")))
    if (arm == "default" && isTRUE(cw)) {
      Q <- ns$joint_precision(f)
      a1 <- tryCatch(ns$re_alias_null(f, Q), error = function(e) NULL)
      cat(sprintf("  alias cols from natural Q: %d\n", NCOL(a1)))
      if (!is.null(jc$null) && !is.null(a1)) {
        # the subspace of the natural-Q columns inside the held null
        P <- qr.Q(qr(jc$null))
        res <- a1 - P %*% crossprod(P, a1)
        cat(sprintf("  natural-Q alias cols outside held null: rel %.3g\n",
                    max(abs(res)) / max(abs(a1))))
      }
    }
  }
}
cat("MS1 DONE\n")
