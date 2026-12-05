# Review of lane ordbeta's fix round, probe I: false positives of the new
# ordbeta_fit_check() (random effects in kappa under a log link, priors,
# near-collinear designs, interactions, offsets, weights, subset), the
# old two-constant-column condition, and the check's cost at n = 1e5.
# Output: dev/reviews/ordbeta-rv-out/i.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(Rmpfr)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
catch <- function(expr) {
  ws <- character(0); ms <- character(0)
  val <- withCallingHandlers(tryCatch(expr, error = function(e) {
    cat("  ERROR:", conditionMessage(e), "\n"); NULL }),
    warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { ms <<- c(ms, conditionMessage(m)); invokeRestart("muffleMessage") })
  ob <- grepl("^ordbeta:", ws)
  cat("  ordbeta warning:", any(ob), "; other warnings:", sum(!ob),
      "; boundary message:", any(grepl("Boundary fit", ms)), "\n")
  if (any(!ob)) cat("   ", substr(ws[!ob], 1, 150), sep = "\n    ")
  invisible(val)
}
show <- function(fit, pat = "xi|kappa") {
  if (is.null(fit)) return(invisible())
  sp <- summary(fit)$spec_pars
  fe <- fixef(fit)
  r <- rbind(sp[grepl(pat, rownames(sp)), 1:2, drop = FALSE],
             fe[grepl(pat, rownames(fe)), 1:2, drop = FALSE])
  print(round(r, 4))
  cat("  logLik", format(as.numeric(logLik(fit)), digits = 10), "\n")
}
gen <- function(seed, n, xi, kappa_i, mu_eta) {
  set.seed(seed)
  mu <- plogis(mu_eta)
  m <- qlogis(mu)
  v <- runif(n)
  ifelse(v < plogis(xi - m), 0, ifelse(v >= plogis(xi + kappa_i - m), 1,
         rbeta(n, mu * 6, (1 - mu) * 6)))
}

cat("\n== 1. no 0, kappa ~ 1 + (1 | g) under log: group-varying share of 1s ==\n")
# xi = -40 leaves no 0; xi + kappa_g = c_g in {-1.5, 0, 1.5, 3} spread
# over 8 groups, so the share of 1s varies by group far more than mu does
set.seed(1)
n <- 1600; G <- 8
g <- factor(rep(1:G, length.out = n))
x <- rnorm(n)
cg <- rep(c(-1.5, 0, 1.5, 3), 2)[g]
kap <- 40 + cg
y <- gen(2, n, -40, kap, 0.3 + 0.5 * x)
d1 <- data.frame(y, x, g)
cat("rows at 0:", sum(y == 0), " at 1:", sum(y == 1), "; share of 1 by group:",
    round(tapply(y == 1, g, mean), 2), "\n")
f1 <- catch(frm(bf(y ~ x, kappa ~ 1 + (1 | g)), family = ordbeta(), data = d1))
show(f1)
if (!is.null(f1)) print(VarCorr(f1))
cat("profile: xi held, kappa ~ 1 + (1 | g) free\n")
for (xv in c(-5, -10, -20, -40, -80)) {
  fo <- eval(parse(text = sprintf("bf(y ~ x, kappa ~ 1 + (1 | g), xi = %g)", xv)))
  fk <- suppressMessages(suppressWarnings(tryCatch(
    frm(fo, family = ordbeta(), data = d1), error = function(e) NULL)))
  if (!is.null(fk)) cat(sprintf("  xi = %4g: logLik %.4f\n", xv, as.numeric(logLik(fk))))
}
cat("the runaway's limit model (no random effect, xi held far):\n")
fl <- suppressMessages(suppressWarnings(frm(bf(y ~ x, xi = -200), family = ordbeta(), data = d1)))
cat(sprintf("  kappa ~ 1, xi = -200: logLik %.4f\n", as.numeric(logLik(fl))))

cat("\n== 2. no 1 with a prior on kappa (MAP has a maximum) ==\n")
d2 <- data.frame(x = rnorm(400))
d2$y <- gen(3, 400, -1.5, 3, 0.2 + 0.6 * d2$x)
d2$y[d2$y == 1] <- 0.99
for (pr in c('set_prior("normal(1, 0.5)", class = "kappa")',
             'set_prior("normal(1, 0.5)", class = "Intercept", dpar = "kappa")')) {
  cat(" prior:", pr, "\n")
  p <- eval(parse(text = pr))
  fo <- if (grepl("dpar", pr)) bf(y ~ x, kappa ~ 1) else bf(y ~ x)
  f2 <- catch(frm(fo, family = ordbeta(), data = d2, prior = p))
  show(f2)
}

cat("\n== 3. designs, no 1 (data of 2) ==\n")
d2$x2 <- d2$x * (1 + 1e-9) + 1e-9 * rnorm(400)
d2$xp <- exp(d2$x)
d2$f <- factor(rep(1:3, length.out = 400))
d2$off <- rnorm(400)
cases <- c("kappa ~ 0 + x + x2", "kappa ~ 0 + f:xp", "kappa ~ 0 + f:x",
           "kappa ~ 1 + offset(off)", "kappa ~ 0 + x + offset(off)",
           "kappa ~ 0 + xp + x")
for (cs in cases) {
  cat(" ", cs, "\n")
  fo <- eval(parse(text = sprintf("bf(y ~ x, %s)", cs)))
  f3 <- catch(frm(fo, family = ordbeta(), data = d2))
}
cat(" weights: zero weight on the rows with xp > 1, kappa ~ 0 + x\n")
d2$w <- ifelse(d2$x > 0, 0, 1)
f3w <- catch(frm(bf(y | weights(w) ~ x, kappa ~ 0 + x), family = ordbeta(), data = d2))
cat("   (positive-weight rows have x < 0, so -x > 0: a proof)\n")
show(f3w)

cat("\n== 4. old condition: no 0, kappa ~ 1 + x under log, xi ~ 1 ==\n")
d4 <- data.frame(x = rnorm(800))
y4 <- gen(5, 800, -40, 40 + 1.5 + 1.2 * d4$x, 0.2 + 0.5 * d4$x)
d4$y <- y4
cat("rows at 0:", sum(y4 == 0), " at 1:", sum(y4 == 1), "\n")
f4 <- catch(frm(bf(y ~ x, kappa ~ 1 + x), family = ordbeta(), data = d4))
show(f4)
for (xv in c(-10, -40, -160)) {
  fo <- eval(parse(text = sprintf("bf(y ~ x, kappa ~ 1 + x, xi = %g)", xv)))
  fk <- suppressMessages(suppressWarnings(frm(fo, family = ordbeta(), data = d4)))
  cat(sprintf("  xi held %g: logLik %.4f\n", xv, as.numeric(logLik(fk))))
}

cat("\n== 5. cost of the check at n = 1e5 ==\n")
n5 <- 1e5
d5 <- data.frame(x = rnorm(n5), f = factor(sample(1:50, n5, TRUE)))
d5$y <- gen(6, n5, -40, 41.5, 0.2 + 0.5 * d5$x)
cat("rows at 0:", sum(d5$y == 0), "\n")
fit5 <- suppressMessages(suppressWarnings(
  frm(bf(y ~ x, kappa ~ 0 + f), family = ordbeta(), data = d5)))
chk <- frmtmb:::ordbeta_fit_check
t5 <- system.time(for (i in 1:3) suppressWarnings(chk(fit5, names(fit5$spec$responses)[1])))
cat("ordbeta_fit_check, kappa ~ 0 + f (50 levels), xi ~ 1, 3 calls:", t5[["elapsed"]], "s\n")
fit5b <- suppressMessages(suppressWarnings(
  frm(bf(y ~ x, kappa ~ 1 + x, xi ~ 1 + x), family = ordbeta(), data = d5)))
t5b <- system.time(for (i in 1:3) suppressWarnings(chk(fit5b, names(fit5b$spec$responses)[1])))
cat("ordbeta_fit_check, kappa ~ 1 + x, xi ~ 1 + x, 3 calls:", t5b[["elapsed"]], "s\n")
t5c <- system.time(fit5c <- suppressMessages(suppressWarnings(
  frm(bf(y ~ x, kappa ~ 0 + f), family = ordbeta(), data = d5))))
cat("whole fit, for scale:", t5c[["elapsed"]], "s\n")
cat("DONE\n")
