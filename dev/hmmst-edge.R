# Reviewer of lane hmmst, punch verification: edge cases of the new $best
# rule on the lane build (build 2).
#   E1  the shipped `$best` condition, extracted from hmm_starts()'s body
#       and driven over a grid of refit logLiks near mode_tol, checked
#       against the properties ?hmm_starts states
#   E2  n = 1, the only refit warned at the better optimum
#   E3  every refit errored
#   E4  every refit and the original warned at one optimum
#   Rscript dev/hmmst-edge.R
# Copied from dev/hmmst-rev-edge.R (the reviewer's) by lane hmmst for its
# punch round 2. Changes: E1 drives the shipped hmm_starts_pick() (the
# rule after the loop) in place of the in-loop condition, which no longer
# exists; and for property C it also counts the rows on which NO choice
# of the original or a refit satisfies A, C and D together.
.libPaths(c("C:/Users/adf44/source/r/wt-hmmst-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.latent)
})
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
cat("frmtmb.latent", format(packageVersion("frmtmb.latent")),
    find.package("frmtmb.latent"), "\n")

grab <- function(expr) {
  box <- new.env()
  box$c <- list()
  v <- withCallingHandlers(expr,
    warning = function(x) {
      box$c[[length(box$c) + 1L]] <- x
      invokeRestart("muffleWarning")
    },
    message = function(x) {
      box$c[[length(box$c) + 1L]] <- x
      invokeRestart("muffleMessage")
    })
  list(value = v, c = box$c)
}

## ---- E1 the rule itself ------------------------------------------------
cat("\n== E1 the shipped $best condition over a grid (mode_tol = 1)\n")
find_cond <- function(e) {
  if (!is.call(e)) return(NULL)
  if (identical(e[[1L]], as.name("if")) &&
      any(grepl("best_warned", deparse(e[[2L]]), fixed = TRUE))) {
    return(e[[2L]])
  }
  for (i in seq_along(e)[-1L]) {
    a <- tryCatch(e[[i]], error = function(err) NULL)
    r <- find_cond(a)
    if (!is.null(r)) return(r)
  }
  NULL
}
pick <- getFromNamespace("hmm_starts_pick", "frmtmb.latent")
cat("helper: hmm_starts_pick", paste(deparse(args(pick))[1L]), "\n")
# the shipped rule on the table: the original at 0, every refit passes
# the gradient test; returns the refit index, 0 for the original
select <- function(ll, w, tol = 1) {
  pick(c(0, ll), c(FALSE, w), rep(TRUE, length(ll) + 1L), tol) - 1L
}
# whether any choice (0 = the original, or a refit) satisfies A, C and D
feasible <- function(ll, w, tol = 1) {
  top <- max(c(0, ll))
  ok <- function(b) {
    bll <- if (b == 0L) 0 else ll[b]
    a <- bll >= top - tol
    cc <- b == 0L || bll > 0 + tol
    d <- b == 0L || !w[b] || !any(!w & abs(ll - bll) <= tol)
    a && cc && d
  }
  any(vapply(0:length(ll), ok, NA))
}
n_c_infeasible <- 0L
vals <- c(0, 0.4, 0.6, 0.9, 1.05, 1.3, 1.5, 1.95, 2.2)
grid <- expand.grid(a = vals, b = vals, c = vals, wa = c(FALSE, TRUE),
                    wb = c(FALSE, TRUE), wc = c(FALSE, TRUE))
bad <- list(A = 0L, B = 0L, C = 0L, D = 0L, E = 0L)
ex <- list()
perms <- list(1:3, c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
for (r in seq_len(nrow(grid))) {
  ll <- c(grid$a[r], grid$b[r], grid$c[r])
  w <- c(grid$wa[r], grid$wb[r], grid$wc[r])
  b <- select(ll, w)
  bll <- if (b == 0L) 0 else ll[b]
  # A: within mode_tol of the highest fit (original at 0 included)
  if (bll < max(c(0, ll)) - 1) { bad$A <- bad$A + 1L; ex$A <- c(ex$A, r) }
  # B: never below the original
  if (bll < 0) { bad$B <- bad$B + 1L; ex$B <- c(ex$B, r) }
  # C: ?hmm_starts "a refit replaces the original only when it is higher
  # by more than the threshold"
  if (b > 0L && !(bll > 0 + 1)) {
    bad$C <- bad$C + 1L; ex$C <- c(ex$C, r)
    n_c_infeasible <- n_c_infeasible + !feasible(ll, w)
  }
  # D: a warned $best has no refit without a warning within mode_tol of
  # it (its re-raised text: "no fit without a warning reached its
  # optimum"; ?hmm_starts: "a converged refit is taken before a warned
  # one")
  if (b > 0L && w[b] && any(!w & abs(ll - bll) <= 1)) {
    bad$D <- bad$D + 1L; ex$D <- c(ex$D, r)
  }
  # E: the same fits in another order give a $best of the same logLik
  # and the same warned flag
  out <- vapply(perms, function(pm) {
    bb <- select(ll[pm], w[pm])
    paste(if (bb == 0L) 0 else ll[pm][bb], if (bb == 0L) NA else w[pm][bb])
  }, "")
  if (length(unique(out)) > 1L) { bad$E <- bad$E + 1L; ex$E <- c(ex$E, r) }
}
cat("grid rows:", nrow(grid), "\n")
cat("property C rows on which no choice satisfies A, C and D:",
    n_c_infeasible, "\n")
cat("property C' (the original exactly when it is within mode_tol of the",
    "top) violated on",
    sum(vapply(seq_len(nrow(grid)), function(r) {
      ll <- c(grid$a[r], grid$b[r], grid$c[r])
      w <- c(grid$wa[r], grid$wb[r], grid$wc[r])
      (select(ll, w) == 0L) != (max(c(0, ll)) <= 1)
    }, NA)), "rows\n")
for (k in names(bad)) {
  cat(sprintf("property %s violated on %d rows", k, bad[[k]]))
  if (bad[[k]]) {
    r <- ex[[k]][1L]
    ll <- c(grid$a[r], grid$b[r], grid$c[r])
    w <- c(grid$wa[r], grid$wb[r], grid$wc[r])
    b <- select(ll, w)
    cat(sprintf("; first: original 0, refits ll=[%s] warned=[%s] -> best %d",
                paste(ll, collapse = ","), paste(w, collapse = ","), b))
  }
  cat("\n")
}
# the smallest gap from the original for which D can occur
dmin <- if (bad$D) {
  min(vapply(ex$D, function(r) {
    ll <- c(grid$a[r], grid$b[r], grid$c[r])
    max(ll)
  }, 0))
} else NA
cat("D needs a refit above the original by at least", dmin,
    "mode_tol on this grid\n")

## ---- real fits ------------------------------------------------------
d4_data <- function() {
  set.seed(2026)
  K <- 2L; N <- 25L; Tg <- 30L
  G <- matrix(c(0.85, 0.15, 0.20, 0.80), 2, 2, byrow = TRUE)
  mu <- c(0, 3); sg <- c(0.6, 0.6); sd_b <- c(0.7, 0.5)
  stat <- local({
    A <- rbind(t(diag(K) - G), 1)
    drop(qr.solve(A, c(rep(0, K), 1)))
  })
  b <- cbind(stats::rnorm(N, 0, sd_b[1L]), stats::rnorm(N, 0, sd_b[2L]))
  d <- do.call(rbind, lapply(seq_len(N), function(g) {
    s <- integer(Tg)
    s[1L] <- sample.int(K, 1L, prob = stat)
    for (t in seq_len(Tg - 1L)) {
      s[t + 1L] <- sample.int(K, 1L, prob = G[s[t], ])
    }
    data.frame(ID = g, t = seq_len(Tg),
               y = stats::rnorm(Tg, mu[s] + b[g, s], sg[s]))
  }))
  d$gf <- factor(d$ID)
  d
}
small_data <- function(seed = 4501L, N = 10L, Tl = 20L) {
  set.seed(seed)
  G <- matrix(c(0.9, 0.1, 0.2, 0.8), 2, 2, byrow = TRUE)
  do.call(rbind, lapply(seq_len(N), function(id) {
    s <- integer(Tl)
    s[1L] <- 1L
    for (t in seq_len(Tl)[-1L]) {
      s[t] <- sample.int(2L, 1L, prob = G[s[t - 1L], ])
    }
    data.frame(id = id, t = seq_len(Tl),
               y = stats::rnorm(Tl, c(0, 3)[s], 0.6))
  }))
}
show <- function(r) {
  ms <- r$value
  cat("   raised:", length(r$c), "\n")
  for (x in r$c) {
    cat("    ", class(x)[1L], " refits", paste(x$refits, collapse = ","),
        ":", substr(conditionMessage(x), 1, 170), "\n")
  }
  tb <- ms$table
  cat("   logLik:", paste(format(tb$logLik, digits = 10), collapse = " "),
      "\n   status:", paste(tb$status, collapse = ","),
      "\n   best", format(as.numeric(logLik_penalized(ms$best)), digits = 10),
      " best_start", ms$best_start, " identical(best, fit):",
      identical(ms$best, r$fit), " spread", format(ms$spread),
      " spread_all", format(ms$spread_all), " modes", nrow(ms$modes), "\n")
  cat("   counts conv/warned/notconv/error:", ms$n_converged, ms$n_warned,
      ms$n_not_converged, ms$n_error, "\n")
  print(ms)
}

fam4 <- hmm(K = 2, gaussian(), time = t, group = ID, init = "stationary")
d4 <- d4_data()
fitT <- suppressWarnings(frm(bf(y ~ 1 + (1 | gf), mu2 ~ 1 + (1 | gf)),
                             family = fam4, data = d4,
                             control = frmtmb_control(grad_tol = 1e-9)))

cat("\n== E2 n = 1, tight arm, seeds 8 and 2\n")
for (sd in c(8L, 2L)) {
  cat("-- seed", sd, "\n")
  r <- grab(hmm_starts(fitT, n = 1, jitter = 2, seed = sd))
  r$fit <- fitT
  show(r)
}

ds <- small_data()
famS <- hmm(K = 2, gaussian(), time = t, group = id)
fitS0 <- frm(bf(y ~ 1), family = famS, data = ds)

cat("\n== E3 every refit errored (small chain, jitter 1e8)\n")
for (sd in 1:3) {
  r <- grab(hmm_starts(fitS0, n = 3, jitter = 1e8, seed = sd))
  r$fit <- fitS0
  cat("-- seed", sd, " errors", r$value$n_error, "\n")
  if (r$value$n_error == 3L) {
    show(r)
    cat("   $conditions lengths:",
        paste(lengths(r$value$conditions), collapse = ","), "\n")
    break
  }
}

cat("\n== E4 the original and every refit warned at one optimum\n")
fitS <- suppressWarnings(frm(bf(y ~ 1), family = famS, data = ds,
                             control = frmtmb_control(grad_tol = 1e-12)))
r <- grab(hmm_starts(fitS, n = 3, jitter = 1, seed = 11L))
r$fit <- fitS
show(r)
cat("done\n")
