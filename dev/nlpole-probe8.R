# Lane nlpole, fix round 2: the refit test of nl_pole_carried() on the
# review's outlier design, seed 1: the rows, the pieces and both refits.
source("dev/nlpole-common.R")
set.seed(101)
x <- runif(400, 0, 4)
y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
k <- order(x)[200]
y[k] <- y[k] + 8
cap <- new.env()
suppressMessages(trace("nl_pole_carried", tracer = quote({
  .e <- get("cap", envir = globalenv())
  .e$a <- list(fit0 = fit0, fit1 = fit1, resp = resp, ck = ck, frame = frame)
}), print = FALSE, where = ns))
r <- tt(frm(bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE),
            data = data.frame(x = x, y = y)))
a <- cap$a
cat("moved row", k, "| warn", wsum(r), "\n")
l0 <- ns$nl_row_loglik(a$fit0, "y"); l1 <- ns$nl_row_loglik(a$fit1, "y")
d <- l1 - l0; o <- order(d, decreasing = TRUE)
cat("top rows", o[1:3], "d", signif(d[o[1:3]], 4), "gain", sum(d), "\n")
wl <- ns$nl_pole_walls(a$frame, a$ck$lp, a$fit1$estimates, a$ck$par,
                       a$ck$at, a$ck$dens)
wl0 <- ns$nl_pole_walls(a$frame, a$ck$lp, a$fit0$estimates, a$ck$par,
                        a$ck$at, a$ck$dens)
cat("bound", unlist(lapply(wl, `[[`, "bound")), "| j", a$ck$j, "\n")
keep <- setdiff(seq_along(d), o[1])
c1 <- a$fit1$estimates[[a$ck$par]][a$ck$at]
c0 <- a$fit0$estimates[[a$ck$par]][a$ck$at]
p1 <- ns$nl_kept_piece(wl, c1, keep); p0 <- ns$nl_kept_piece(wl0, c0, keep)
cat("c1", c1, "piece", p1, "| c0", c0, "piece", p0, "\n")
cat("par1", a$fit1$opt$par, "| par0", a$fit0$opt$par, "\n")
r1 <- ns$nl_rows_refit(a$fit1, "y", keep, a$ck$j, p1)
r0 <- ns$nl_rows_refit(a$fit0, "y", keep, a$ck$j, p0)
r1u <- ns$nl_rows_refit(a$fit1, "y", keep)
cat("refit kept", r1, "(unbounded", r1u, ") replaced", r0, "lead", r1 - r0,
    "| at start", sum(l1[keep]), sum(l0[keep]), "\n")
# why the refit of the replaced fit does not move
f <- function(p) {
  l <- ns$nl_row_loglik_at(a$fit0, "y", ns$nl_par_est(a$fit0, p))
  if (is.null(l)) Inf else -sum(l[keep])
}
p <- a$fit0$opt$par
cat("names", names(p), "\n")
cat("f(p0)", f(p), "f(p0 + 0.01 e_k):",
    vapply(seq_along(p), function(i) { q <- p; q[i] <- q[i] + 0.01; f(q) }, 0),
    "\n")
o <- nlminb(p, f)
cat("nlminb:", o$objective, o$convergence, o$message, o$evaluations, "\n")
