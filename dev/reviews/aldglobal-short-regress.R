# Short review of aldglobal fix round 1, item 5: heavyE seed 3 (the
# search's point 0.291 above the fit) and tinyE seed 3 (global before,
# local now). The likelihood at the search's own (p, g) by an exact LP,
# and the reference with a wider grid in g.
#   Rscript dev/reviews/aldglobal-short-regress.R
lib_arg <- "lane"
source("dev/reviews/aldglobal-review-common.R")
src <- readLines("dev/reviews/aldglobal-review-scale.R")
i0 <- grep("^mk <- function", src); i1 <- grep("^res <- NULL", src) - 1
eval(parse(text = src[i0:i1]))
ll_at <- function(X, y, z, w, p, g) {
  W <- sum(w)
  W * (log(p) + log1p(-p)) - W * (ref_logT(X, y, log(w) - g * z, p) -
                                    log(W)) - g * sum(w * z) - W
}
for (cs in c("heavyE", "tinyE")) {
  m <- mk(cs, 3)
  r <- cap(frm(m$fo, family = asym_laplace(), data = m$d))
  f <- r$v
  ce <- f$opt$ald_cert
  ll <- as.numeric(logLik(f))
  X <- cbind(1, m$d$x); z <- m$d$z; w <- m$d$w; y <- m$d$y
  cat(sprintf("%s s3: code %d global %s ll %.8f | %s\n", cs,
              f$opt$convergence, isTRUE(ce$global), ll,
              paste(unique(r$wc), collapse = ",")))
  cat("  local:", ce$local %||% "", "\n")
  s <- ce$search
  if (!is.null(s$p) && !is.null(s$g)) {
    # the search's g is on the centered z; the likelihood is the same
    zc <- z - sum(w * z) / sum(w)
    v <- ll_at(X, y, zc, w, s$p, s$g)
    cat(sprintf("  search point p %.6f g %.6f value %.8f; exact LP there %.8f (%+.4f above the fit)\n",
                s$p, s$g, s$value %||% NA, v, v - ll))
    cat(sprintf("  sd(z) %.3f, reference grid half-width 8/sd(z) = %.3f, |g| / that %.2f\n",
                stats::sd(z), 8 / stats::sd(z), abs(s$g) / (8 / stats::sd(z))))
  }
  for (mult in c(1, 4, 16)) {
    ref <- ref_est(X, y, z, w, L = mult * 8 / stats::sd(z), ngrid = 801 * mult)
    cat(sprintf("  ref L x%2d: %.8f at g %.4f (edge %s), %+.4f above the fit\n",
                mult, ref$ll, ref$g, ref$edge, ref$ll - ll))
  }
}
cat("DONE\n")
