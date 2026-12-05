# Review of lane ordbeta's fix round 2, probe L: probe K's seeds and the
# prior cases; ordbeta_lp_plain() and the identity-identity branch with
# random effects and offsets (profile must rise); ordbeta_rising() with
# kappa ~ 1 + (1 | g) and no row at 1 (profile must rise); a smooth in
# kappa; ordbeta_row_groups() on tricky doubles; timing at n = 1e5.
# Output: dev/reviews/ordbeta-rv-out/l.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
q <- function(e) suppressMessages(suppressWarnings(e))
fitw <- function(...) {
  ws <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) {
    cat("  ERROR:", conditionMessage(e), "\n"); NULL }),
    warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  cat("  ordbeta warning:", any(grepl("^ordbeta:", ws)), "; other warnings:",
      sum(!grepl("^ordbeta:", ws)), "\n")
  f
}
prof <- function(fo_txt, d, fam, vals, what) {
  for (v in vals) {
    fo <- eval(parse(text = sprintf(fo_txt, v)))
    fk <- q(tryCatch(frm(fo, family = fam, data = d), error = function(e) NULL))
    if (!is.null(fk)) cat(sprintf("    %s held %6g: logLik %.4f\n", what, v,
                                  as.numeric(logLik(fk))))
  }
}
gen <- function(n, xi, kap, mu_eta) {
  mu <- plogis(mu_eta); m <- qlogis(mu); u <- runif(n)
  ifelse(u < plogis(xi - m), 0, ifelse(u >= plogis(xi + kap - m), 1,
         rbeta(n, mu * 6, (1 - mu) * 6)))
}

cat("\n== 1. probe K seeds 31 and 32: no 0, kappa ~ 1 + (1 | g), log ==\n")
for (seed in c(31, 32)) {
  set.seed(seed)
  G <- 40; n <- 4000
  g <- factor(rep(seq_len(G), length.out = n)); x <- rnorm(n)
  v <- rnorm(G, 0, 0.6)
  y <- gen(n, -12, exp(log(13) + v)[g], 0.3 + 0.5 * x)
  d <- data.frame(y, x, g)
  cat(" seed", seed, ": rows at 0", sum(y == 0), "\n")
  f <- fitw(bf(y ~ x, kappa ~ 1 + (1 | g)), family = ordbeta(), data = d)
}

cat("\n== 2. priors, no 1 ==\n")
set.seed(3)
d2 <- data.frame(x = rnorm(400))
d2$y <- gen(400, -1.5, 3, 0.2 + 0.6 * d2$x)
d2$y[d2$y == 1] <- 0.99
cat(" class kappa:\n")
f <- fitw(bf(y ~ x), family = ordbeta(), data = d2,
          prior = set_prior("normal(1, 0.5)", class = "kappa"))
cat(" Intercept of kappa:\n")
f <- fitw(bf(y ~ x, kappa ~ 1), family = ordbeta(), data = d2,
          prior = set_prior("normal(1, 0.5)", class = "Intercept", dpar = "kappa"))
cat(" bound only, ub = 3 on kappa (flat density):\n")
f <- fitw(bf(y ~ x), family = ordbeta(), data = d2,
          prior = set_prior("", class = "kappa", ub = 3))
if (!is.null(f)) print(summary(f)$spec_pars["kappa", 1:2])
cat(" prior on mu's slope only (absent case, must warn):\n")
f <- fitw(bf(y ~ x), family = ordbeta(), data = d2,
          prior = set_prior("normal(0, 1)", class = "b", coef = "x"))

cat("\n== 3. no 1, kappa ~ 1 + (1 | g), log: rising needs no plain predictor ==\n")
set.seed(7)
G <- 20; n <- 2000
g <- factor(rep(seq_len(G), length.out = n)); x <- rnorm(n)
y <- gen(n, -1.5, exp(log(3) + rnorm(G, 0, 0.5))[g], 0.2 + 0.5 * x)
d3 <- data.frame(y = ifelse(y == 1, 0.99, y), x, g)
f <- fitw(bf(y ~ x, kappa ~ 1 + (1 | g)), family = ordbeta(), data = d3)
prof("bf(y ~ x, kappa ~ 0 + offset(rep(%g, length(x))) + (1 | g))", d3, ordbeta(),
     c(1, 2, 3, 4), "log kappa intercept")

cat("\n== 4. no 0, identity xi and identity kappa, kappa ~ 1 + (1 | g) + offset(o) ==\n")
set.seed(8)
o <- runif(n, 0, 0.5)
kap4 <- 13 + rnorm(G, 0, 1.5)[g] + o
y <- gen(n, -12, kap4, 0.3 + 0.5 * x)
d4 <- data.frame(y, x, g, o)
cat(" rows at 0:", sum(y == 0), "\n")
f <- fitw(bf(y ~ x, kappa ~ 1 + (1 | g) + offset(o)),
          family = ordbeta(link_kappa = "identity"), data = d4)
prof("bf(y ~ x, kappa ~ 1 + (1 | g) + offset(o), xi = %g)", d4,
     ordbeta(link_kappa = "identity"), c(-6, -12, -24, -48, -96), "xi")
cat(" same data, log kappa (lp not plain: no warning expected):\n")
f <- fitw(bf(y ~ x, kappa ~ 1 + (1 | g) + offset(o)), family = ordbeta(), data = d4)
cat(" same data, log kappa ~ s(x) (smooth: no warning expected):\n")
f <- fitw(bf(y ~ x, kappa ~ s(x)), family = ordbeta(), data = d4)
cat(" lp_plain on these kappa predictors:\n")
for (fo in list(bf(y ~ x, kappa ~ 1), bf(y ~ x, kappa ~ 1 + (1 | g)),
                bf(y ~ x, kappa ~ 1 + offset(o)), bf(y ~ x, kappa ~ s(x)),
                bf(y ~ x, kappa ~ 0 + g))) {
  fr <- q(frm(fo, family = ordbeta(), data = d4, dry_run = "frame"))
  fr <- if (!is.null(fr$frame)) fr$frame else fr
  key <- grep("kappa", names(fr$linpreds), value = TRUE)[1]
  cat("   ", deparse(fo$pforms$kappa), ":",
      frmtmb:::ordbeta_lp_plain(fr$linpreds[[key]]), "\n")
}

cat("\n== 5. ordbeta_row_groups() on tricky doubles ==\n")
rg <- frmtmb:::ordbeta_row_groups
oldkey <- function(X) { k <- apply(X, 1L, function(r) paste(sprintf("%a", r), collapse = ","))
  match(k, unique(k)) }
X <- rbind(c(0, 1), c(-0, 1), c(1, 1), c(1 + .Machine$double.eps, 1),
           c(NaN, 1), c(NaN, 1), c(NA, 1), c(1, 1 - .Machine$double.eps / 2), c(0, 1))
print(cbind(X, new = rg(X), old = oldkey(X)))
cat(" -0 and 0: new same group", rg(X)[1] == rg(X)[2], "; old same group", oldkey(X)[1] == oldkey(X)[2], "\n")
set.seed(1)
for (it in 1:3) {
  M <- matrix(sample(c(0, -0, 1, 2, 1 + 2^-52, 0.1, 0.1 + 2^-56), 3e4, TRUE), ncol = 3)
  a <- rg(M); b <- oldkey(M)
  Mn <- M + 0
  cat(" random 1e4 x 3: groups new", max(a), "old", max(b),
      "; old on (M + 0)", max(oldkey(Mn)),
      "; new == old on M + 0:", identical(a, oldkey(Mn)), "\n")
}

cat("\n== 6. timing at n = 1e5 ==\n")
set.seed(2)
n5 <- 1e5
f50 <- factor(sample(1:50, n5, TRUE))
Xk <- model.matrix(~ 0 + f50)
Xx <- matrix(1, n5, 1)
tt <- function(expr) { r <- numeric(3); for (i in 1:3) r[i] <- system.time(expr)[["elapsed"]]; min(r) }
cat(" ordbeta_xi_falls, log kappa ~ 0 + f (50), xi ~ 1:",
    tt(frmtmb:::ordbeta_xi_falls(Xx, Xk, FALSE, FALSE, TRUE, TRUE)), "s; result",
    frmtmb:::ordbeta_xi_falls(Xx, Xk, FALSE, FALSE, TRUE, TRUE), "\n")
cat(" ordbeta_xi_falls, log1p xi:",
    tt(frmtmb:::ordbeta_xi_falls(Xx, Xk, TRUE, FALSE, TRUE, TRUE)), "s\n")
Xc <- cbind(1, rnorm(n5), rnorm(n5))
cat(" ordbeta_xi_falls, kappa ~ 1 + x1 + x2 (continuous):",
    tt(frmtmb:::ordbeta_xi_falls(Xx, Xc, FALSE, FALSE, TRUE, TRUE)), "s\n")
cat(" ordbeta_rising, ~ 0 + f (50):", tt(frmtmb:::ordbeta_rising(Xk)), "s\n")
cat(" row groups alone, 1e5 x 50:", tt(rg(Xk)), "s\n")
cat("DONE\n")
