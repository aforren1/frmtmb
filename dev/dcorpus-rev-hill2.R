# Reviewer (d089 dcorpus): does the Hill step model have a maximum?
# The lane's proof (cases/d-nl-hill-step.R) says no: the profile in h falls
# to x^h's overflow at h 308 and the limit h -> Inf is 757.7469. Here the
# same likelihood in log space (Emax * plogis(h (log x - log EC50)), no
# overflow), the profile in h past 308, the best point by a polished
# multi-start, and frm() on that body from that point.
#   Rscript dev/dcorpus-rev-hill2.R
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_case("dev/fitcorpus/cases/d-nl-hill-step.R")
d <- cs$data(cs$seed)
x <- d$x; y <- d$y; n <- length(y)
nll <- function(v) {  # v = (Emax, log EC50, log h, log sigma)
  mu <- v[1] * plogis(exp(v[3]) * (log(x) - v[2]))
  -sum(dnorm(y, mu, exp(v[4]), log = TRUE))
}
prof <- function(h) {
  best <- Inf; bp <- NULL
  for (e in seq(log(4.5), log(5.5059), length.out = 60)) {
    o <- optim(c(10, e, log(h), log(0.5)), function(v) nll(c(v[1:2], log(h), v[4])),
               method = "BFGS", control = list(reltol = 1e-15, maxit = 3000))
    if (o$value < best) { best <- o$value; bp <- o$par }
  }
  c(best, exp(bp[2]))
}
for (h in c(124, 200, 305, 308, 350, 400, 450, 500, 550, 600, 700, 800, 1000,
            2000, 5000)) {
  r <- prof(h)
  cat(sprintf("hill2 profile h %-6g fn %.7f EC50 %.7f\n", h, r[1], r[2]))
}
set.seed(11)
best <- Inf; bp <- NULL; nreach <- 0; vals <- numeric(300)
for (i in 1:300) {
  v0 <- c(runif(1, 8, 12), runif(1, log(4.5), log(5.6)), runif(1, log(50),
          log(3000)), log(0.5))
  o <- optim(v0, nll, method = "Nelder-Mead",
             control = list(maxit = 20000, reltol = 1e-14))
  o <- optim(o$par, nll, method = "BFGS",
             control = list(maxit = 5000, reltol = 1e-15))
  vals[i] <- o$value
  if (o$value < best) { best <- o$value; bp <- o$par }
}
cat(sprintf("hill2 multistart 300: best %.7f reached (within 1e-3) by %d; at Emax %.6f EC50 %.7f h %.3f sigma %.6f\n",
            best, sum(vals <= best + 1e-3), bp[1], exp(bp[2]), exp(bp[3]),
            exp(bp[4])))
g <- numDeriv::grad(nll, bp)
H <- numDeriv::hessian(nll, bp)
cat("hill2 gradient at best", paste(sprintf("%.2e", g), collapse = " "),
    "; Hessian eigenvalues", paste(sprintf("%.3g", eigen(H)$values),
                                   collapse = " "), "\n")
# rows inside the transition at the best point
mu <- bp[1] * plogis(exp(bp[3]) * (log(x) - bp[2]))
mid <- which(mu > 0.01 * bp[1] & mu < 0.99 * bp[1])
cat("rows strictly inside the transition:", length(mid), " x",
    paste(sprintf("%.5f", sort(x[mid])), collapse = " "), "\n")
# the package's own tape at the best point (h beyond 308 overflows x^h)
fit <- suppressWarnings(suppressMessages(cs$fit(d)))
p <- fit$opt$par
p[] <- c(bp[1], exp(bp[2]), exp(bp[3]), bp[4])[seq_along(p)]
cat("package tape at the best point:", as.numeric(fit$obj$fn(p)),
    " (names", paste(names(fit$opt$par), collapse = ","), ")\n")
# frm() on the overflow-free body from the best point
f2 <- tryCatch(suppressMessages(frm(bf(y ~ Emax * inv_logit(h * (log(x) - lEC50)),
                                   Emax + lEC50 + h ~ 1, nl = TRUE), data = d,
                                start = list(beta = c(bp[1], bp[2], exp(bp[3]))))),
               error = function(e) e, warning = function(w) w)
if (inherits(f2, "condition")) cat("frm log-space body:", class(f2)[1],
                                   conditionMessage(f2), "\n") else
  cat(sprintf("frm log-space body from the best point: objective %.7f conv %d par %s\n",
              f2$opt$objective, f2$opt$convergence,
              paste(signif(f2$opt$par, 8), collapse = " ")))
cat("HILL2 DONE\n")
