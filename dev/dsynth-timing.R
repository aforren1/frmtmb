# Lane dsynth (design round d089), punch list item 11: the start check's
# cost with a timing control, interleaved in one process.
#   Rscript dev/dsynth-timing.R <case-id>
# Run from the worktree root; writes dev/dsynth-out/timing/<id>.tsv.
#
# Draw 0 of the case. One discarded warm-up frm(). Then 3 rounds, each in
# this order: frm() (slot a); the dry-run tape and the 16 starts of
# dev/dsynth-policy.R (cold start + 15 Halton points, +- 2, clipped);
# the flat test's Hessian at frm()'s point (ds_curv()); frm() (slot b).
# Reported, each the minimum over the rounds: frm_a, frm_b, starts (tape
# + 16 nlminb), hess. The timing control is frm_a / frm_b and must read
# near 1.0. The start check's cost is (frm + starts + hess) / frm with
# frm = min(frm_a, frm_b). proc.time() ticks at 10 ms here, so the
# script uses Sys.time().
a <- commandArgs(TRUE)
id <- a[1]
source("C:/Users/adf44/source/r/frmtmb-wt-dsynth/dev/dsynth-lib.R")
out <- file.path(ds_tree, "dev", "dsynth-out", "timing")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
primes <- function(n) { p <- integer(0); x <- 2L
  while (length(p) < n) { if (all(x %% p[p <= sqrt(x)] != 0)) p <- c(p, x)
    x <- x + 1L }
  p }
halton <- function(i, b) { f <- 1; r <- 0
  while (i > 0) { f <- f / b; r <- r + f * (i %% b); i <- i %/% b }
  r }
d <- fc_draw_data(cs, 0)
sec <- function(expr) { t0 <- as.numeric(Sys.time()); force(expr)
  as.numeric(Sys.time()) - t0 }
invisible(fc_capture(cs$fit(d)))
starts_run <- function(fit) {
  tp <- fc_capture(cs$fit(d, dry_run = "objective"))$value
  ob <- tp$obj
  np <- length(ob$par)
  bd <- if (!is.null(fit$cache$bounds)) fit$cache$bounds else
    list(lower = -Inf, upper = Inf)
  lo <- rep_len(as.numeric(bd$lower %||% -Inf), np)
  hi <- rep_len(as.numeric(bd$upper %||% Inf), np)
  p0 <- tryCatch(ds_cold_start(tp, ob), error = function(e) as.numeric(ob$par))
  set.seed(20261210); sh <- stats::runif(np)
  pr <- primes(np); K <- 16L
  st <- rbind(p0, t(vapply(seq_len(K - 1L), function(i) {
    uu <- (vapply(pr, function(bb) halton(i, bb), 0) + sh) %% 1
    p0 + 2 * (2 * uu - 1) }, numeric(np))))
  eps <- 1e-8 * pmax(1, abs(st))
  st <- pmin(pmax(st, matrix(lo, K, np, byrow = TRUE) + eps),
             matrix(hi, K, np, byrow = TRUE) - eps)
  for (j in seq_len(K)) tryCatch(suppressWarnings(stats::nlminb(st[j, ],
    ob$fn, ob$gr, lower = lo, upper = hi,
    control = list(iter.max = 1000, eval.max = 1000))), error = function(e) NULL)
  invisible(NULL)
}
R <- list()
for (r in 1:3) {
  fit <- NULL
  ta <- sec(fit <- fc_capture(cs$fit(d))$value)
  ts <- sec(starts_run(fit))
  th <- sec(ds_curv(fit$obj, as.numeric(fit$opt$par), fit$par_units %||% 1))
  tb <- sec(fc_capture(cs$fit(d)))
  R[[r]] <- c(frm_a = ta, starts = ts, hess = th, frm_b = tb)
}
M <- do.call(rbind, R)
m <- apply(M, 2, min)
frm <- min(m["frm_a"], m["frm_b"])
row <- data.frame(id = id, kind = cs$kind, frm_a = m["frm_a"], frm_b = m["frm_b"],
                  starts = m["starts"], hess = m["hess"],
                  control = m["frm_a"] / m["frm_b"],
                  cost_starts = (frm + m["starts"] + m["hess"]) / frm,
                  cost_flat = (frm + m["hess"]) / frm, row.names = NULL)
fc_write_tsv(row, file.path(out, paste0(id, ".tsv")))
cat(sprintf("%s control %.3f cost_starts %.3g cost_flat %.3g\n", id,
            row$control, row$cost_starts, row$cost_flat))
cat("DSYNTH TIMING CASE DONE", id, "\n")
