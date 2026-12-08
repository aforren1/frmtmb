.libPaths(c("C:/Users/adf44/source/r/wt-routeb-lib", "C:/Users/adf44/source/r/rellib-r28", "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
binlev <- function(c0, seed) { set.seed(seed); n <- 300; g <- factor(rep(1:20, each = 15)); trt <- rep(c(TRUE, FALSE), length.out = n); z <- rnorm(n); b0 <- rnorm(20, 0, 0.5)[g]; b1 <- rnorm(20, 0, 0.5)[g]; x <- c0 + trt + 0.01 * z; y <- 0.5 + b0 + (0.3 + b1) * (x - c0) + rnorm(n); data.frame(g = g, x = x, y = y) }
q <- function(expr) suppressWarnings(suppressMessages(expr))
options(width = 150)
for (c0 in c(2, 1)) {
d <- binlev(c0, 4); fo <- y ~ x + (1 + x | g)
f <- q(frm(fo, data = d))
dz <- d; dz$x <- (d$x - mean(d$x)) / sd(d$x)
z <- q(frm(fo, data = dz))
plan <- ns$autoscale_decide(f$frame, frmtmb_control(autoscale = TRUE), FALSE)
str(plan, max.level = 4)
pre <- ns$autoscale_prefit(f$spec, f$frame, f$bform, f$call, REML = FALSE, start = NULL, control = f$control, lower = NULL, upper = NULL, prior = NULL, quadrature = FALSE, plan = plan)
s <- pre$fit
cat("c0", c0, "theta user", signif(f$opt$par, 5), "\n pre", signif(s$opt$par, 5), "\n twin", signif(z$opt$par, 5), "\n")
r <- function(u, v) max(abs(u - v)) / max(abs(v))
cat("fitted err rel: D-Z", r(q(fitted(f))[,2], q(fitted(z))[,2]), " pre-Z", r(q(fitted(s))[,2], q(fitted(z))[,2]), "\n")
ct <- ns$centered_tape(f); print(signif(ct$J, 4))
}
