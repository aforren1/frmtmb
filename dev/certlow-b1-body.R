# Lane certlow, review B1/M2: test-se-reparam.R's body (seed 2, A = 0.05)
# on 20 ulp draws. Per draw: the certificate, the SE check's losses with
# their source (se_flat_src()), and how far the stop is below the maximum
# (the exact maximum: for each k the rest is lm(); k by optimize()).
# Usage: Rscript dev/certlow-b1-body.R <before|after>
source("dev/certlow-head.R")
src <- readLines("dev/certlow-p1.R")
i0 <- grep("^body_fit <- function", src)
eval(parse(text = src[i0:(i0 + 14)]))
prof <- function(d) {
  X <- as.matrix(cbind(1, d[paste0("x", 1:6)]))
  rss <- function(k) sum(stats::lm.fit(cbind(X, exp(-k * d$z)), d$y)$residuals^2)
  o <- stats::optimize(rss, c(0.01, 5), tol = 1e-12)
  n <- nrow(d)
  -n / 2 * (log(2 * pi * o$objective / n) + 1)
}
for (k in 0:19) {
  r <- body_fit(2, 0.05, k)
  f <- r$fit
  llmax <- prof(r$d)
  an <- f$cache$se_fit_an %||% f$cache$se_analysis
  lost <- ns$sdr_of(f)$se_lost
  s <- ns$se_flat_src(f)
  ev <- an$ev
  cat(sprintf("k %2d code %d level %-12s [%s] short_by %.3g | tier %s minev %.3g | lost %s | src %s\n",
              k, f$opt$convergence, f$cert$level,
              paste(names(f$cert$reasons), collapse = ";"),
              llmax - (-f$opt$objective), format(an$tier %||% NA),
              if (length(ev)) min(ev) / max(abs(ev)) else NA,
              paste(names(lost), lost, sep = "=", collapse = ","),
              paste(names(s), s, sep = "=", collapse = ",")))
}
cat("B1-BODY DONE\n")
