# Lane ordinal, fix round 1: cheaper exact forms of cauchit's ordinal log
# odds q(x) = log F(x) - log(1 - F(x)), F the standard Cauchy CDF.
#   A  the current form: v = exp(asinh(x)), log(atan(v)) - log(atan(1/v))
#   B  the small tail as atan(1 / |x|) and the sign of x:
#      q = sign(x) (log(pi - r) - log(r)), r = atan(1 / |x|)
#   A2 A with one log of the ratio of the two atan()
#   C  both tails with no sign: L = pi F and U = pi (1 - F), each from
#      atan() of x clamped to [-1, 1] and of 1 / x clamped outside it,
#      summed so that the small one is formed without cancellation
# For each: accuracy of value and derivative on doubles and on the tape
# against a 256-bit Rmpfr reference, from |x| = 1e-300 to 1e300 and at
# 0; operations per row; 50 x (fn + jac) of cumulative("cauchit") over
# 5000 rows with q swapped in, against the base build's plain form.
# Usage: Rscript dev/ordinal-r87-fx-cauchy.R
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(Rmpfr)
})
ns <- asNamespace("frmtmb")
relu <- function(d) 0.5 * (d + abs(d))
cand <- list(
  A = function(x) {
    v <- exp(asinh(x))
    log(atan(v)) - log(atan(1 / v))
  },
  # A2: A with one log of the ratio rather than a difference of two
  A2 = function(x) {
    v <- exp(asinh(x))
    log(atan(v) / atan(1 / v))
  },
  B = function(x) {
    r <- atan(1 / abs(x))
    sign(x) * (log(pi - r) - log(r))
  },
  C = function(x) {
    c1 <- x - relu(x - 1)
    c1 <- c1 + relu(-1 - c1)
    xp <- 1 + relu(x - 1)
    xn <- -1 - relu(-1 - x)
    at <- atan(c1)
    ap <- atan(1 / xp)
    an <- atan(1 / xn)
    L <- ((pi / 2 + at) - ap) - an
    U <- ((pi / 2 - at) + an) + ap
    log(L) - log(U)
  },
  # D: L = pi F and U = pi (1 - F) from t = atan(c), c = x clamped to
  # [-1, 1], and w = atan(1 / z), z = x held at +-1 inside [-1, 1]; the
  # constants cancel exactly where L or U is small. max(|x|, 1) is
  # |x| + relu(1 - |x|), exact for |x| >= 1, so c is exactly +-1 there.
  # s0 is sign(x) with 1 at 0, a constant on the tape.
  D = function(x) {
    sx <- sign(x)
    s0 <- sx + 1 - sx * sx
    a <- abs(x)
    M <- a + relu(1 - a)
    t <- atan(x / M)
    w <- atan(1 / (s0 * M))
    k <- s0 * (pi / 4)
    L <- ((pi / 2 + t) + k) - w
    U <- ((pi / 2 - t) - k) + w
    log(L) - log(U)
  })
PI <- Const("pi", 256)
# pi F and pi (1 - F), each formed from its own tail at 256 bits: the
# small one is atan(1 / |x|), the large one pi less it
tails <- function(x) {
  X <- mpfr(x, 256)
  sm <- atan(1 / abs(X))
  sm[x == 0] <- PI / 2
  L <- ifelse(x < 0, 1, 0) * sm + ifelse(x < 0, 0, 1) * (PI - sm)
  L[x == 0] <- PI / 2
  list(L = L, U = PI - L, X = X)
}
ref <- function(x) {
  tl <- tails(x)
  U <- tl$U
  U[x > 0] <- atan(1 / tl$X[x > 0])
  log(tl$L) - log(U)
}
dref <- function(x) {
  # q'(x) = f / (F (1 - F)) = pi / ((1 + x^2) L U)
  tl <- tails(x)
  U <- tl$U
  U[x > 0] <- atan(1 / tl$X[x > 0])
  PI / ((1 + tl$X^2) * tl$L * U)
}
mag <- 10^seq(-300, 300, by = 10)
xs <- c(-rev(mag), -2, -1, -0.5, 0, 0.5, 1, 2, mag)
rv <- asNumeric(ref(xs))
rd <- asNumeric(dref(xs))
for (nm in names(cand)) {
  q <- cand[[nm]]
  v <- q(xs)
  tp <- RTMB::MakeTape(function(x) q(x), xs)
  vt <- as.numeric(tp(xs))
  g <- diag(as.matrix(tp$jacobian(xs)))
  # q near 0 is a difference of two logs near log(1/2), so its error
  # there is absolute, as the density reads it
  ev <- abs(v - rv) / pmax(abs(rv), 1)
  et <- abs(vt - rv) / pmax(abs(rv), 1)
  eg <- abs(g - rd) / pmax(abs(rd), 1e-300)
  # the derivative is a double only where 1 / x^2 does not underflow
  gok <- abs(xs) < 1e150
  cat(sprintf(paste("CAUCHY %s value max rel %.2e (doubles) %.2e (tape) |",
                    "derivative max rel %.2e for |x| < 1e150, non-finite %d,",
                    "at x = 0: %.6f (true %.6f)\n"),
              nm, max(ev[is.finite(ev)]), max(et[is.finite(et)]),
              max(eg[gok]), sum(!is.finite(g[gok])), g[xs == 0],
              rd[xs == 0]))
  wv <- which.max(ifelse(is.finite(et), et, Inf))
  cat(sprintf("CAUCHY %s worst value at x = %g: %.17g (true %.17g)
",
              nm, xs[wv], vt[wv], rv[wv]))
  cat(sprintf("CAUCHY %s derivative NaN or off at: %s
", nm,
              paste(format(xs[gok & !(eg < 1e-12)]), collapse = " ")))
  worst <- which.max(ifelse(gok & is.finite(eg), eg, 0))
  cat(sprintf("CAUCHY %s worst derivative at x = %g: %.6g (true %.6g)\n",
              nm, xs[worst], g[worst], rd[worst]))
}
# operations per row, and the cost on a cumulative tape
nops <- function(tp) {
  o <- trimws(capture.output(print(tp$print()))[-1])
  nm <- sub(" .*", "", o)
  nm <- nm[nzchar(nm) & !nm %in% c("InvOp", "DepOp", "OpName:")]
  tab <- sort(table(nm), decreasing = TRUE)
  sprintf("%d ops [%s]", length(nm),
          paste(sprintf("%s %d", names(tab), as.integer(tab)), collapse = ", "))
}
set.seed(1)
n <- 5000
x <- rnorm(n)
y <- sample(1:4, n, TRUE)
tau_raw <- c(-1, log(1.5), log(1.5))
L0 <- ns$frmtmb_links
timeit <- function(tp, p) {
  min(vapply(1:3, function(r) system.time(for (i in 1:50) {
    tp(p)
    tp$jacobian(p)
  })[["elapsed"]], 0))
}
for (nm in names(cand)) {
  cat(sprintf("OPS q %s: %s\n", nm, ops <- nops(RTMB::MakeTape(cand[[nm]],
                                                               0.3))))
  L <- L0
  L$cauchit$ord_logit_eta <- cand[[nm]]
  unlockBinding("frmtmb_links", ns)
  assign("frmtmb_links", L, envir = ns)
  fc <- ns$cumulative("cauchit")
  tc <- RTMB::MakeTape(function(p) {
    sum(fc$lpdf(y, list(mu = p[1] * x), list(),
                list(tau_raw = c(p[2], tau_raw[-1]))))
  }, c(0.5, -1))
  cat(sprintf("TIME %s cumulative(\"cauchit\") n=5000 50x(fn+jac) %.3f s\n",
              nm, timeit(tc, c(0.5, -1))))
}
cat("CAUCHY DONE\n")
