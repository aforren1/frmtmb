# High-precision reference for the COM-Poisson accuracy table (lane
# compoisk). Rmpfr at 128 bits: for each (mu, nu) of the grid, the log
# normalizing constant, the first two cumulants of (Y, -lgamma(Y + 1)),
# the log mass at four counts and the log CDF and log survivor at four
# counts, in the mode form (log lambda = nu log mu) and in the mean form
# (log lambda solved so that the mean is mu). Output:
# dev/compoisk-out/ref.rds. Library-independent (it uses no frmtmb).
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
suppressMessages(library(Rmpfr))
B <- 128
args <- commandArgs(TRUE)
quick <- length(args) && args[1] == "quick"

# the counts holding all but exp(-110) of the mass, found in doubles
range_of <- function(llam, nu) {
  lmu <- llam / nu
  mu <- exp(lmu)
  m <- floor(mu)
  lw <- function(j) j * llam - nu * lgamma(j + 1)
  top <- lw(m)
  hi <- m
  step <- max(16, ceiling(sqrt((mu + 1) / nu)))
  repeat {
    j <- hi + seq_len(step)
    v <- lw(j)
    if (v[step] < top - 110 && llam - nu * log(j[step] + 1) < 0) {
      hi <- j[which(v < top - 110)[1]]
      break
    }
    hi <- hi + step
    step <- step * 2
  }
  lo <- m
  step <- max(16, ceiling(sqrt((mu + 1) / nu)))
  while (lo > 0) {
    j <- pmax(lo - seq_len(step), 0)
    v <- lw(j)
    k <- which(v < top - 110)
    if (length(k)) { lo <- j[k[1]]; break }
    lo <- j[step]
    step <- step * 2
  }
  c(lo, hi)
}

# a tail beyond the range of the mass: from its first count, out to where
# the weights have fallen exp(-110) below that count's
tail_end <- function(j0, llam, nu, dir) {
  lw <- function(j) j * llam - nu * lgamma(j + 1)
  top <- lw(j0)
  j <- j0
  repeat {
    j <- if (dir > 0) j + 64 else max(j - 64, 0)
    if (dir < 0 && j == 0) return(0)
    if (lw(j) < top - 110 && (dir < 0 || llam - nu * log(j + 1) < 0)) return(j)
  }
}

mp_point <- function(llam_mp, nu, ys, qs) {
  llam <- asNumeric(llam_mp)
  rg0 <- rg <- range_of(llam, nu)
  # the CDF and survivor at qs, where a tail lies past the mass's range
  qs <- qs[qs >= 0]
  if (length(qs)) {
    if (max(qs) + 1 > rg[2] - 1) {
      rg[2] <- max(rg[2], tail_end(max(qs) + 1, llam, nu, 1))
    }
    if (min(qs) < rg[1] + 1) {
      rg[1] <- min(rg[1], tail_end(min(qs), llam, nu, -1))
    }
  }
  j <- seq(rg[1], rg[2])
  jm <- mpfr(j, B)
  lgj <- lgamma(jm + 1)
  num <- mpfr(nu, B)
  lw <- jm * llam_mp - num * lgj
  mx <- max(lw)
  w <- exp(lw - mx)
  s <- sum(w)
  logZ <- mx + log(s)
  p <- w / s
  E1 <- sum(p * jm)
  E2 <- sum(p * (-lgj))
  V <- sum(p * (jm - E1)^2)
  C <- sum(p * (jm - E1) * (-lgj - E2))
  V2 <- sum(p * (-lgj - E2)^2)
  lpmf <- vapply(ys, function(y) asNumeric(y * llam_mp - num *
    lgamma(mpfr(y + 1, B)) - logZ), 0)
  cdf <- t(vapply(qs, function(q) {
    inl <- j <= q
    sl <- if (any(inl)) sum(w[inl]) else mpfr(0, B)
    su <- if (any(!inl)) sum(w[!inl]) else mpfr(0, B)
    c(asNumeric(log(sl / s)), asNumeric(log(su / s)))
  }, c(0, 0)))
  list(logZ = asNumeric(logZ), E1 = asNumeric(E1), E2 = asNumeric(E2),
       V = asNumeric(V), C = asNumeric(C), V2 = asNumeric(V2),
       lpmf = lpmf, lF = cdf[, 1], lS = cdf[, 2], range = rg0,
       logZ_mp = logZ, E1_mp = E1, V_mp = V)
}

mus <- c(1e-3, 0.1, 0.5, 1, 3, 10, 50, 99.9, 100 - 1e-9, 100 + 1e-9,
         100.5, 150, 300, 1000, 1e4)
nus <- c(1e-4, 1e-3, 0.01, 0.05, 0.3, 1, 2, 3, 10, 50, 199.9, 200.1, 1000)
grid <- expand.grid(mu = mus, nu = nus)
# region boundaries: TMB's (mu = 100, mu nu = 200, nu = 2 mu) and
# brms's (mu nu = 200, mu / nu = 50), each approached from both sides
eps <- 1e-9
bnd <- rbind(c(150, 200 / 150 - eps), c(150, 200 / 150 + eps),
             c(101, 202 - eps), c(101, 202 + eps),
             c(1000, 0.2 - eps), c(1000, 0.2 + eps),
             c(1000, 20 - eps), c(1000, 20 + eps),
             c(100 + eps, 3), c(100 - eps, 3),
             c(100 + eps, 50), c(100 - eps, 50),
             c(1, 1e-4), c(3000, 0.05), c(700, 0.3), c(100.5, 50))
grid <- rbind(grid, setNames(as.data.frame(bnd), c("mu", "nu")))
if (quick) grid <- grid[c(1, 50, 100, 150), ]
cat("points:", nrow(grid), "\n")
out <- vector("list", nrow(grid))
t0 <- proc.time()[[3]]
for (i in seq_len(nrow(grid))) {
  mu <- grid$mu[i]
  nu <- grid$nu[i]
  # terms the sum needs, from the mode form
  llam_mode <- nu * log(mpfr(mu, B))
  rg <- range_of(asNumeric(llam_mode), nu)
  if (diff(rg) > 4e5) {
    cat(sprintf("SKIP %d mu %.10g nu %.10g: %d terms\n", i, mu, nu, diff(rg)))
    next
  }
  sd <- sqrt(max(mu, 1) / nu)
  m <- floor(mu)
  ys <- unique(pmax(0, round(c(0, m, m + 3 * sd, m + 8 * sd))))
  qs <- unique(pmax(0, round(c(m - 3 * sd, m, m + 3 * sd, m + 8 * sd))))
  mode <- mp_point(llam_mode, nu, ys, qs)
  # the mean form: Newton in mpfr from the mode form's rate
  # the start only sets how many steps it takes: the lane build's
  # double-precision solve where it is installed
  st0 <- tryCatch(frmtmb:::cmp_solve(log(mu), nu), error = function(e) NaN)
  ll <- if (is.finite(st0)) mpfr(st0, B) else llam_mode
  lm <- log(mpfr(mu, B))
  for (it in 1:60) {
    a <- mp_point(ll, nu, 0, 0)
    st <- (log(a$E1_mp) - lm) * a$E1_mp / a$V_mp
    ll <- ll - st
    if (abs(asNumeric(st)) < 1e-30) break
  }
  mean <- if (abs(asNumeric(st)) < 1e-30) mp_point(ll, nu, ys, qs) else NULL
  if (!is.null(mean)) mean$llam <- asNumeric(ll)
  out[[i]] <- list(mu = mu, nu = nu, ys = ys, qs = qs,
                   mode = mode[!grepl("_mp$", names(mode))],
                   mean = if (!is.null(mean)) mean[!grepl("_mp$", names(mean))])
  cat(sprintf("%d mu %.10g nu %.10g terms %d mean-form %s %.0fs\n", i, mu, nu,
              diff(rg) + 1, if (is.null(mean)) "FAILED" else "ok",
              proc.time()[[3]] - t0))
}
saveRDS(list(grid = grid, out = out),
        file.path(compoisk_wt, if (quick) "dev/compoisk-out/ref-quick.rds" else
                    "dev/compoisk-out/ref.rds"))
cat("REF DONE\n")
