# Lane ordbeta: the no-0 check's cost at n = 1e5 with kappa ~ 0 + f
# (50 levels) and xi ~ 1, the review's case (short check, finding 3).
# The old row keys (apply + sprintf("%a")) against the new exact codes
# (ordbeta_row_groups()), interleaved in one process, 3 rounds, minimum
# taken; a control that runs the new code twice must read 1.
# Output: dev/ordbeta-out/timing.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
old_falls <- function(Xx, Xk, log1p_xi) {
  d <- qr.coef(qr(Xx), rep(1, nrow(Xx)))
  d[is.na(d)] <- 0
  u <- drop(Xx %*% d)
  tol <- 1e-8 * max(abs(u))
  rkey <- function(X) apply(X, 1L, function(r) paste(sprintf("%a", r),
                                                     collapse = ","))
  key <- rkey(Xk)
  U <- Xk[!duplicated(key), , drop = FALSE]
  if (nrow(U) != qr(U)$rank) return(FALSE)
  g <- match(key, unique(key))
  if (any(tapply(u, g, function(z) max(z) - min(z)) > tol)) return(FALSE)
  if (log1p_xi) {
    kx <- rkey(Xx)
    if (any(tapply(kx, g, function(z) length(unique(z))) > 1L)) return(FALSE)
  }
  TRUE
}
new_falls <- function(Xx, Xk, log1p_xi) {
  frmtmb:::ordbeta_xi_falls(Xx, Xk, log1p_xi, FALSE, TRUE, TRUE)
}
set.seed(1)
n <- 1e5
f <- factor(sample(sprintf("l%02d", 1:50), n, TRUE))
Xk <- model.matrix(~ 0 + f)
Xx <- matrix(1, n, 1)
tm <- function(fun, lp) system.time(r <- fun(Xx, Xk, lp))[["elapsed"]]
res <- list(old = numeric(), new = numeric(), new2 = numeric())
for (lp in c(FALSE, TRUE)) {
  for (k in 1:3) {
    res$old <- c(res$old, tm(old_falls, lp))
    res$new <- c(res$new, tm(new_falls, lp))
    res$new2 <- c(res$new2, tm(new_falls, lp))
  }
  cat(sprintf("log1p %s: old %.2f s, new %.3f s, control new/new %.2f; same answer: %s\n",
              lp, min(tail(res$old, 3)), min(tail(res$new, 3)),
              min(tail(res$new2, 3)) / max(min(tail(res$new, 3)), 0.01),
              identical(old_falls(Xx, Xk, lp), new_falls(Xx, Xk, lp))))
}
# the grouping itself against the old keys: the same partition
key <- apply(Xk, 1L, function(r) paste(sprintf("%a", r), collapse = ","))
g_old <- match(key, unique(key))
g_new <- frmtmb:::ordbeta_row_groups(Xk)
cat("same partition:", identical(g_old, g_new), "groups", max(g_new), "\n")
cat("DONE\n")
