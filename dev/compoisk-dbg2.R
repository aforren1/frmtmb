# Lane compoisk: the NaN gradient of compois() at mean 10, nu 199.9.
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
suppressPackageStartupMessages(library(RTMB))
ns <- asNamespace("frmtmb")
mu <- 10; nu <- 199.9
ll <- ns$cmp_solve(log(mu), nu)
ys <- c(0, 10, 11, 12)
for (k in 0:3) {
  s <- ns$cmp_sums(rep(ll, 4), rep(nu, 4), ys, ys, rep(0, 4), 3L)
}
print(s)
s1 <- ns$cmp_sums(ll, nu, 0, -1, 1, 4L)
print(s1)
f <- function(p) sum(ns$cmp_lpmf(ys, p[1], p[2]))
F <- MakeTape(f, c(ll, nu))
print(F$jacobian(c(ll, nu)))
g <- function(p) ns$cmp_loglambda(p[1], p[2])
G <- MakeTape(g, c(log(mu), nu))
print(G$jacobian(c(log(mu), nu)))
