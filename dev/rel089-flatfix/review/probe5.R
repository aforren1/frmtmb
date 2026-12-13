# Review of the flat fix: three follow-ups.
# (a) d-nl-ridge-weakprior draw 0: the case's ridge moves (a, k, theta_1)
#     together. Which parameters the verdict names, each one's loading on
#     the flat directions at unit diagonal, and theta_1's SE from the
#     full inverse (what the fix keeps) against the inverse without the
#     flat directions.
# (b) test-se-limit.R: which y ~ x fit the final build flags (the
#     worker's log names asym_laplace()).
# (c) test-cs-factor.R's yo ~ mo(m) + cs(mc): is the middle monotonic
#     step aliased with the category-specific effect of the coarsening?
#     Compare the maximum with a model that has only the outer two steps.
#   Rscript dev/rel089-flatfix/review/probe5.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
source("dev/fitcorpus/lib.R")
q <- function(x) suppressWarnings(suppressMessages(x))
cat("== (a)\n")
cs <- fc_load_cases("d-nl-ridge-weakprior")[[1]]
fit <- q(cs$fit(fc_draw_data(cs, 0)))
p <- fit$opt$par
on <- ns$outer_par_names(fit)
cat("outer:", on, "\n est:", signif(p, 6), "\n")
cat("named:", fit$cert$reasons$flat$pars, "\n")
H <- ns$cert_flat_hessian(fit$obj, p)$H
H <- (H + t(H)) / 2
D <- sqrt(diag(H))
S <- H / outer(D, D)
e <- eigen(S, symmetric = TRUE)
rel <- e$values / max(abs(e$values))
cat("scaled eigenvalues / largest:", signif(rel, 3), "\n")
fl <- rel < 1e-6
Q <- e$vectors[, fl, drop = FALSE]
cat("loading on the flat directions (unit diagonal):\n")
print(setNames(signif(sqrt(rowSums(Q^2)), 3), on))
# the case's ridge tangent in natural units: (a, -k, 1) on (a, k, theta_1)
v <- setNames(rep(0, length(p)), on)
v["a_(Intercept)"] <- p[3]; v["k_(Intercept)"] <- -p[4]; v["theta_1"] <- 1
vs <- v * D; vs <- vs / sqrt(sum(vs^2))
cat("ridge tangent at unit diagonal, normalized:\n"); print(signif(vs, 3))
cat("its Rayleigh quotient / largest eigenvalue:", signif(sum(vs * (S %*% vs)) / max(e$values), 3), "\n")
V0 <- solve(H)
Sp <- e$vectors[, !fl, drop = FALSE] %*% diag(1 / e$values[!fl], sum(!fl)) %*% t(e$vectors[, !fl, drop = FALSE])
Vp <- Sp / outer(D, D)
cat("SE full inverse / without the flat directions / shown by vcov():\n")
se <- q(sqrt(diag(vcov(fit, full = TRUE))))
print(data.frame(par = on, full = signif(sqrt(diag(V0)), 4), pinv = signif(sqrt(diag(Vp)), 4),
                 shown = signif(se, 4)), row.names = FALSE)
cat("== (b)\n")
for (delta in c(1e-3, 1e-4, 1e-5)) {
  dp <- data.frame(x = c(seq(0, 10, length.out = 30), 15 - delta, 15),
                   y = c(rep(0L, 30), 1L, 1L))
  cap <- fc_capture(frm(y ~ x, family = poisson(), data = dp))
  f <- cap$value
  fl <- f$cert$evidence$flat
  cat(sprintf("poisson two counts delta %g: level %s flat %s ratio %.3g coords %s pars %s lost %s warnings: %s\n",
              delta, f$cert$level, fl$flat, fl$ratio, fl$coords,
              paste(fl$pars, collapse = "+"),
              paste(names(ns$sdr_of(f)$se_lost), ns$sdr_of(f)$se_lost, sep = ":", collapse = ","),
              paste(substr(cap$wmsg, 1, 90), collapse = " | ")))
  cat("   est", signif(f$opt$par, 6), " maxgrad", signif(max(abs(f$obj$gr(f$opt$par))), 3), "\n")
}
cat("== (c)\n")
set.seed(1907)
n <- 300
d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
d$m <- factor(sample(1:4, n, TRUE), ordered = TRUE)
d$f <- factor(sample(c("a", "b", "c"), n, TRUE))
d$yo <- sample(1:3, n, TRUE)
d$mc <- factor(ifelse(as.integer(d$m) <= 2L, "lo", "hi"))
d$s1 <- as.numeric(as.integer(d$m) >= 2L)
d$s3 <- as.numeric(as.integer(d$m) >= 4L)
ca <- fc_capture(frm(bf(yo ~ mo(m) + cs(mc)) + sratio(), data = d))
cb <- fc_capture(frm(bf(yo ~ s1 + s3 + cs(mc)) + sratio(), data = d))
a <- ca$value; b <- cb$value
cat("A mo(m) + cs(mc): logLik", format(as.numeric(logLik(a)), digits = 12), "npar", length(a$opt$par),
    "level", a$cert$level, "\n   est", signif(a$opt$par, 5), "\n")
cat("B s1 + s3 + cs(mc): logLik", format(as.numeric(logLik(b)), digits = 12), "npar", length(b$opt$par),
    "level", b$cert$level, "\n   est", signif(b$opt$par, 5), "\n")
cat("A - B:", as.numeric(logLik(a)) - as.numeric(logLik(b)), "\n")
cat("PROBE5 DONE\n")
