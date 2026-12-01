# Review of lane nlpole: the 5199 design with a bounded-density family.
# Binomial (20 trials), logit p = 1 / (x - p0), p0 0.003 below the first
# row above a hole of half-width 0.3; and bernoulli. REF is the best
# profile maximum (a profiled by optimize()) over the gaps within 6 rows
# of p0 and the run beside the hole; nl_wall_rises() calls are traced.
#   REV_ARM=before|after Rscript dev/reviews/nlpole-review-binnear.R
source("dev/reviews/nlpole-review-common.R")
f_b <- bf(y | trials(n) ~ a / (x + b), a + b ~ 1, nl = TRUE)
f_be <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
nll <- function(a, b, x, y, n) {
  -sum(dbinom(y, n, plogis(a / (x + b)), log = TRUE))
}
pro <- function(b, x, y, n) {
  -optimize(function(a) nll(a, b, x, y, n), c(-50, 50))$objective
}
ref <- function(x, y, n, p0) {
  w <- sort(unique(-x))
  k <- which.min(abs(w + p0))
  best <- c(-Inf, NA)
  for (i in max(1, k - 6):min(length(w) - 1, k + 6)) {
    o <- optimize(function(b) pro(b, x, y, n), c(w[i], w[i + 1]),
                  maximum = TRUE, tol = 1e-12)
    if (o$objective > best[1]) best <- c(o$objective, o$maximum)
  }
  best
}
wr <- list()
if (exists("nl_wall_rises", ns)) suppressMessages(trace("nl_wall_rises", exit = quote({
  wr[[length(wr) + 1L]] <<- returnValue()
}), print = FALSE, where = ns))
for (fam in c("binomial", "bernoulli")) for (s in 1:5) {
  set.seed(s)
  x <- runif(300, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  p0 <- min(x[x > 2]) - 0.003
  set.seed(s + 900)
  n <- if (fam == "binomial") rep(20, length(x)) else rep(1, length(x))
  y <- rbinom(length(x), n, plogis(1 / (x - p0)))
  d <- data.frame(x = x, y = y, n = n)
  g <- ref(x, y, n, p0)
  wr <- list()
  r <- if (fam == "binomial") {
    tt(frm(f_b, data = d, family = binomial()))
  } else {
    tt(frm(f_be, data = d, family = bernoulli()))
  }
  if (iserr(r)) { cat("BN", fam, s, "ERROR", r$msg, "\n"); next }
  cat(sprintf(paste0("BN %s %d | ll %.6f ref %.6f at b %.6f (-p0 %.6f) ",
                     "short %.4f | b %.6f code %s | wall_rises %s | w %s",
                     " m %s\n"),
              fam, s, ll(r), g[1], g[2], -p0, g[1] - ll(r),
              r$estimates$beta[2], r$opt$convergence,
              paste(unlist(wr), collapse = ","), cls(r, "w"), cls(r, "m")))
  for (m in attr(r, "mt")) if (grepl("does not return", m)) {
    cat("   REFUSED:", substr(m, 1, 500), "\n")
  }
}
cat("DONE\n")
