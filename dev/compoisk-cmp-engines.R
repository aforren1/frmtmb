# Lane compoisk, fix round: the per-row engine (cmp_row(), installed)
# against the batched engine it replaced (dev/compoisk-engine-v1.R,
# sourced into its own environment), on 400 random rows (seed 9):
# values and derivative orders 1 to 4 for kind 0 (mass, CDF, survivor
# ranges) and kind 1; then the time of one call over the rows. Derivatives
# are compared against the scale of the whole distribution's cumulants of
# that order, since a range holding nearly all the mass has derivatives
# near 0 that both engines give as rounding.
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
ns <- asNamespace("frmtmb")
old <- new.env(parent = ns)
sys.source(file.path(compoisk_wt, "dev/compoisk-engine-v1.R"), old)
set.seed(9)
n <- 400
lmu <- runif(n, log(1e-3), log(3e3))
nu <- exp(runif(n, log(1e-3), log(200)))
llam <- nu * lmu
mu <- exp(lmu)
sdv <- sqrt((mu + 1) / pmin(nu, 1))
y <- pmax(0, round(mu + sample(c(-3, 0, 2, 8), n, TRUE) * sdv))
kind <- sample(c(0, 0, 0, 1), n, TRUE)
lo <- ifelse(kind == 1, 0, sample(c(0, 1), n, TRUE) * y)
hi <- ifelse(kind == 1, -1, ifelse(lo == 0, y, sample(c(-1, 1), n, TRUE) * y))
hi[hi > 0 & hi < lo] <- lo[hi > 0 & hi < lo]
a <- old$cmp_sums(llam, nu, lo, hi, kind, 4L)
t0 <- proc.time()[["elapsed"]]
b <- ns$cmp_sums(llam, nu, lo, hi, kind, 4L)
tb <- proc.time()[["elapsed"]] - t0
t0 <- proc.time()[["elapsed"]]
a2 <- old$cmp_sums(llam, nu, lo, hi, kind, 4L)
ta <- proc.time()[["elapsed"]] - t0
rel <- function(x, y) max(abs(x - y) / pmax(1, abs(y)), na.rm = TRUE)
cat(sprintf("value: max rel diff %.3e; NaN old %d new %d\n", rel(b$val, a$val),
            sum(is.nan(a$val)), sum(is.nan(b$val))))
for (k in 1:4) {
  sc <- apply(abs(a$der[[k]]), 1, max)
  d <- abs(b$der[[k]] - a$der[[k]]) / pmax(1e-300, sc)
  cat(sprintf("order %d: max diff / row's largest entry %.3e\n", k,
              max(d[is.finite(d)])))
}
cat(sprintf("time for %d rows at order 4: batched %.2f s, per row %.2f s\n",
            n, ta, tb))
for (o in c(0L, 1L)) {
  t0 <- proc.time()[["elapsed"]]
  for (r in 1:5) old$cmp_sums(llam, nu, lo, hi, kind, o)
  ta <- proc.time()[["elapsed"]] - t0
  t0 <- proc.time()[["elapsed"]]
  for (r in 1:5) ns$cmp_sums(llam, nu, lo, hi, kind, o)
  tb <- proc.time()[["elapsed"]] - t0
  cat(sprintf("5 calls at order %d: batched %.2f s, per row %.2f s\n", o, ta, tb))
}
cat("\n## worst rows of order 1 and 2\n")
for (k in 1:2) {
  sc <- apply(abs(a$der[[k]]), 1, max)
  d <- apply(abs(b$der[[k]] - a$der[[k]]), 1, max) / pmax(1e-300, sc)
  w <- order(-d)[1:4]
  for (i in w) {
    cat(sprintf("k %d row %d llam %.6g nu %.6g lo %g hi %g kind %g | old %s | new %s\n",
                k, i, llam[i], nu[i], lo[i], hi[i], kind[i],
                paste(signif(a$der[[k]][i, ], 6), collapse = " "),
                paste(signif(b$der[[k]][i, ], 6), collapse = " ")))
  }
}
cat("\n## derivatives against the scale of the whole distribution's cumulants\n")
z <- ns$cmp_sums(llam, nu, rep(0, n), rep(-1, n), rep(1, n), 4L)
for (k in 1:4) {
  sc <- pmax(apply(abs(z$der[[k]]), 1, max), apply(abs(a$der[[k]]), 1, max))
  d <- apply(abs(b$der[[k]] - a$der[[k]]), 1, max) / sc
  cat(sprintf("order %d: max diff / scale %.3e at row %d\n", k, max(d), which.max(d)))
}
