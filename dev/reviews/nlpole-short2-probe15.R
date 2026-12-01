# Second short check of lane nlpole: DENSE15 sd 1 seed 2, the pieces and
# the ends of the two refits without the two rows beside the pole.
source("dev/reviews/nlpole-review-common.R")
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
cap <- NULL
suppressMessages(trace("nl_pole_carried", tracer = quote({
  cap <<- list(f0 = fit0, f1 = fit1, resp = resp, ck = ck, fr = frame)
}), print = FALSE, where = ns))
set.seed(15000 + 2)
x <- runif(15, 0, 4)
d <- data.frame(x = x, y = 1 / (x - 2) + rnorm(15, 0, 1))
r <- suppressWarnings(suppressMessages(frm(f_ab, data = d)))
ck <- cap$ck; fr <- cap$fr
keep <- setdiff(1:15, c(14, 15))
end_of <- function(fit, piece) {
  f <- function(p) {
    l <- ns$nl_row_loglik_at(fit, cap$resp, ns$nl_par_est(fit, p))
    if (is.null(l)) Inf else -sum(l[keep])
  }
  bx <- ns$fit_outer_box(fit); p0 <- fit$opt$par
  lo <- rep_len(bx$lower, length(p0)); hi <- rep_len(bx$upper, length(p0))
  if (is.finite(piece[1])) lo[ck$j] <- piece[1] + 1e-6 * max(1, abs(piece[1]))
  if (is.finite(piece[2])) hi[ck$j] <- piece[2] - 1e-6 * max(1, abs(piece[2]))
  o <- nlminb(p0, f, lower = lo, upper = hi)
  c(start = p0, end = o$par, ll = -o$objective)
}
for (nm in c("f1", "f0")) {
  fit <- cap[[nm]]
  wl <- ns$nl_pole_walls(fr, ck$lp, fit$estimates, ck$par, ck$at, ck$dens)
  c0 <- fit$estimates[[ck$par]][ck$at]
  pc <- ns$nl_kept_piece(wl, c0, keep)
  cat(nm, "b", c0, "piece", pc, "\n")
  print(signif(end_of(fit, pc), 7))
}
cat("rows x sorted:", signif(sort(x), 5), "\n")
cat("DONE\n")
