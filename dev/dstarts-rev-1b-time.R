# Reviewer, phase 1b item (4): the policy cost ratios on 5 controls,
# in one warm process, arms interleaved, minimum over 5 rounds, each arm
# repeated inside a round so that it lasts >= 0.3 s. Arms: F1 = frm()
# draw 0; A_k = the tape (dry_run = "objective") plus k nlminb() runs
# from the lane's starts (dev/dstarts-1b-policy.R, same Halton shift and
# box); F2 = frm() again (the control: F2 / F1 must read 1.0).
#   Rscript dev/dstarts-rev-1b-time.R
setwd("C:/Users/adf44/source/r/frmtmb-wt-dstarts")
source("dev/dstarts-1b-lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ids <- c("c-ber-glm-b", "c-gau-ri-b", "c-weib-ri-a", "c-gau-rs-a-reml", "c-ber-rs-b")
primes <- function(n) { p <- integer(0); x <- 2L
  while (length(p) < n) { if (all(x %% p[p <= sqrt(x)] != 0)) p <- c(p, x); x <- x + 1L }; p }
halton <- function(i, b) { f <- 1; r <- 0
  while (i > 0) { f <- f / b; r <- r + f * (i %% b); i <- i %/% b }; r }
Aruns <- function(cs, d, fit, K) {
  ob <- suppressWarnings(suppressMessages(cs$fit(d, dry_run = "objective")))$obj
  np <- length(ob$par)
  bd <- fit$cache$bounds %||% list(lower = -Inf, upper = Inf)
  lo <- rep_len(as.numeric(bd$lower %||% -Inf), np); hi <- rep_len(as.numeric(bd$upper %||% Inf), np)
  p0 <- as.numeric(ob$par)
  set.seed(20261210); sh <- stats::runif(np); pr <- primes(np)
  st <- rbind(p0, t(vapply(seq_len(15L), function(i) {
    u <- (vapply(pr, function(bb) halton(i, bb), 0) + sh) %% 1; p0 + 2 * (2 * u - 1) }, numeric(np))))
  eps <- 1e-8 * pmax(1, abs(st))
  st <- pmin(pmax(st, matrix(lo, 16, np, byrow = TRUE) + eps), matrix(hi, 16, np, byrow = TRUE) - eps)
  for (j in seq_len(K)) suppressWarnings(stats::nlminb(st[j, ], ob$fn, ob$gr, lower = lo, upper = hi,
                                                       control = list(iter.max = 1000, eval.max = 1000)))
  invisible(NULL)
}
for (id in ids) {
  cs <- fc_load_cases(id)[[1]]
  d <- fc_draw_data(cs, 0)
  fitf <- function() suppressWarnings(suppressMessages(cs$fit(d)))
  fit <- fitf(); fit <- fitf()                 # warm-up, twice
  t1 <- system.time(fitf())[["elapsed"]]
  reps <- max(1L, ceiling(0.3 / max(t1, 0.005)))
  arm <- list(F1 = function() fitf(), A4 = function() Aruns(cs, d, fit, 4L),
              A8 = function() Aruns(cs, d, fit, 8L), A16 = function() Aruns(cs, d, fit, 16L),
              F2 = function() fitf())
  tim <- matrix(NA_real_, 5, length(arm), dimnames = list(NULL, names(arm)))
  for (r in 1:5) for (a in names(arm)) {
    t0 <- Sys.time(); for (i in seq_len(reps)) arm[[a]]()
    tim[r, a] <- as.numeric(Sys.time() - t0, units = "secs") / reps
  }
  m <- apply(tim, 2, min)
  cat(sprintf("%-18s reps %3d  frm %.4f s  control F2/F1 %.3f | A4 %.2f A8 %.2f A16 %.2f | H4 %.2f H8 %.2f H16 %.2f (x frm)\n",
              id, reps, m[["F1"]], m[["F2"]] / m[["F1"]], m[["A4"]] / m[["F1"]], m[["A8"]] / m[["F1"]],
              m[["A16"]] / m[["F1"]], 1 + m[["A4"]] / m[["F1"]], 1 + m[["A8"]] / m[["F1"]], 1 + m[["A16"]] / m[["F1"]]))
}
cat("DONE\n")
