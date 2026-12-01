# Short review of aldglobal fix round 1, item 2: the early stop of an
# inner search proved more than ald_scale_coarse = 1 below the best.
# Designs whose profile in the quantile has several maxima far apart
# (bimodal or strongly skewed errors) with sigma ~ z, against the
# independent reference; also a quantile box, and ald_scale_coarse set
# to 0 in session (no early stop) to compare the two searches' values.
#   Rscript dev/reviews/aldglobal-short-coarse.R <designs> <seeds>
a <- commandArgs(TRUE)
lib_arg <- "lane"
designs <- strsplit(a[1], ",")[[1]]
seeds <- eval(parse(text = a[2]))
source("dev/reviews/aldglobal-review-common.R")
ns <- asNamespace("frmtmb")
mk2 <- function(des, s, n = 200) {
  set.seed(8800 + s)
  x <- stats::rnorm(n); z <- stats::rnorm(n)
  e <- switch(des,
    bimod = ifelse(stats::runif(n) < 0.5, -3 * abs(stats::rnorm(n)),
                   0.3 * stats::rexp(n)),
    skewR = stats::rexp(n) ^ 2,
    skewL = -stats::rexp(n) ^ 2,
    gap = ifelse(stats::runif(n) < 0.15, 6, 0) + 0.2 * stats::rnorm(n),
    stats::rnorm(n))
  y <- 1 + 0.5 * x + exp(0.6 * z) * e
  data.frame(x = x, z = z, y = y, w = 1)
}
res <- NULL
coarse0 <- get("ald_scale_coarse", ns)
for (des in designs) for (s in seeds) {
  d <- mk2(des, s)
  X <- cbind(1, d$x)
  utils::assignInNamespace("ald_scale_coarse", coarse0, ns)
  r <- cap(frm(bf(y ~ x, sigma ~ z), family = asym_laplace(), data = d))
  ev1 <- r$v$opt$ald_cert$search$evals %||% NA
  utils::assignInNamespace("ald_scale_coarse", Inf, ns)
  r0 <- cap(frm(bf(y ~ x, sigma ~ z), family = asym_laplace(), data = d))
  ev0 <- r0$v$opt$ald_cert$search$evals %||% NA
  utils::assignInNamespace("ald_scale_coarse", coarse0, ns)
  ref <- ref_est(X, d$y, d$z, d$w)
  out <- judge(sprintf("%s s%d", des, s), r, ref)
  l1 <- as.numeric(logLik(r$v)); l0 <- as.numeric(logLik(r0$v))
  cat(sprintf("   evals coarse %s / no early stop %s | ll coarse - no-stop %+.3e | global %s / %s\n",
              ev1, ev0, l1 - l0, isTRUE(r$v$opt$ald_cert$global),
              isTRUE(r0$v$opt$ald_cert$global)))
  if (!is.null(out)) res <- rbind(res, cbind(out, des = des,
                                             diff = l1 - l0))
  # a quantile box that excludes the fit's quantile region
  pq <- r$v$opt$ald_cert$search$p %||% 0.5
  bx <- if (pq > 0.5) c(0.05, 0.4) else c(0.6, 0.95)
  rb <- cap(frm(bf(y ~ x, sigma ~ z, quantile ~ 1), family = asym_laplace(),
                data = d, prior = set_prior("", class = "Intercept",
                                            dpar = "quantile",
                                            lb = qlogis(bx[1]),
                                            ub = qlogis(bx[2]))))
  refb <- ref_est(X, d$y, d$z, d$w, p_lo = bx[1], p_hi = bx[2])
  outb <- judge(sprintf("%s s%d box [%.2f,%.2f]", des, s, bx[1], bx[2]), rb,
                refb)
  if (!is.null(outb)) res <- rbind(res, cbind(outb, des = paste0(des, "box"),
                                              diff = NA))
}
for (k in split(res, res$des)) {
  cat(sprintf(paste0("SUMMARY %-9s n %d | global %d | proved-below-ref %d | ",
                     "max gap among global %.3e | max |coarse - no-stop| %s\n"),
              k$des[1], nrow(k), sum(k$global), sum(k$bad),
              if (any(k$global)) max(k$gap[k$global]) else NA,
              format(max(abs(k$diff)), digits = 3)))
}
cat("DONE\n")
