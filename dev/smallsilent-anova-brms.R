# Lane smallsilent, item 6128: brms 2.23.0's own same-response rule
# (hash_response(), which loo_compare() and model_weights() read), on
# the pairs of dev/smallsilent-anova.R, with empty fits (no compile).
#   Rscript dev/smallsilent-anova-brms.R
.libPaths("C:/Users/adf44/AppData/Local/R/win-library/4.6")
suppressPackageStartupMessages(library(brms))
cat("brms", format(packageVersion("brms")), "\n")
set.seed(11)
n <- 80
d <- data.frame(x = rnorm(n))
d$y <- d$x + rnorm(n)
d$c1 <- ifelse(d$y > 1, "right", "none")
d$c2 <- "none"
d$w <- runif(n, 0.5, 2)
d$one <- 1
d$s <- runif(n, 0.5, 1.5)
d$nt <- 10L
d$k <- rbinom(n, 10, 0.4)
d$nt2 <- 12L
d$keep <- d$x > -1.5
e <- function(f, fam = gaussian()) {
  brm(f, data = d, family = fam, empty = TRUE)
}
h <- function(fit) brms:::hash_response(fit)
sdn <- function(fit) {
  sd <- standata(fit, re_formula = NA, internal = TRUE,
                 check_response = TRUE, only_response = TRUE)
  paste(names(sd), collapse = " ")
}
pairs <- list(
  "cens(c1) vs cens(c2)" = list(y | cens(c1) ~ 1, y | cens(c2) ~ x),
  "cens(c2) (all none) vs no cens" = list(y | cens(c2) ~ 1, y ~ x),
  "weights(w) vs none" = list(y | weights(w) ~ 1, y ~ x),
  "weights(one) vs none" = list(y | weights(one) ~ 1, y ~ x),
  "se(s) vs none" = list(y | se(s) ~ 1, y ~ x),
  "trunc(lb = -5) vs none" = list(y | trunc(lb = -5) ~ 1, y ~ x),
  "trunc(lb = -5) vs trunc(lb = -4)" = list(y | trunc(lb = -5) ~ 1,
                                            y | trunc(lb = -4) ~ x))
for (nm in names(pairs)) {
  a <- suppressMessages(suppressWarnings(e(pairs[[nm]][[1]])))
  b <- suppressMessages(suppressWarnings(e(pairs[[nm]][[2]])))
  cat(sprintf("%-36s same hash %-5s | %s | %s\n", nm,
              identical(h(a), h(b)), sdn(a), sdn(b)))
}
bp <- list("trials(nt) vs trials(10)" = list(k | trials(nt) ~ 1,
                                             k | trials(10) ~ x),
           "trials(nt) vs trials(nt2)" = list(k | trials(nt) ~ 1,
                                              k | trials(nt2) ~ x))
for (nm in names(bp)) {
  a <- suppressMessages(suppressWarnings(e(bp[[nm]][[1]], binomial())))
  b <- suppressMessages(suppressWarnings(e(bp[[nm]][[2]], binomial())))
  cat(sprintf("%-36s same hash %-5s | %s | %s\n", nm,
              identical(h(a), h(b)), sdn(a), sdn(b)))
}
# subset(): brms keeps it to multivariate models; mi() on y
d$ym <- d$y
d$ym[1:5] <- NA
a <- suppressMessages(suppressWarnings(e(bf(ym | mi() ~ x))))
b <- suppressMessages(suppressWarnings(e(bf(ym | mi() ~ 1))))
cat(sprintf("%-36s same hash %-5s | %s\n", "mi() ~ x vs mi() ~ 1",
            identical(h(a), h(b)), sdn(a)))
cat("done\n")
