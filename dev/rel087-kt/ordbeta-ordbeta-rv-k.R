# Review of lane ordbeta's fix round, probe K: a correct fit that the new
# no-0 check warns on. No row at 0; kappa ~ 1 + (1 | g) under the log
# link with a skewed spread of the upper cutpoint across groups, which
# only a finite xi can express (kappa_g = exp(b + v_g) is lognormal, and
# xi + kappa_g tends to a normal law as xi -> -Inf).
# Output: dev/reviews/ordbeta-rv-out/k.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
q <- function(e) suppressMessages(suppressWarnings(e))
for (seed in c(31, 32)) {
  set.seed(seed)
  G <- 40; n <- 4000
  g <- factor(rep(seq_len(G), length.out = n))
  x <- rnorm(n)
  xi <- -12
  v <- rnorm(G, 0, 0.6)
  kap <- exp(log(13) + v)[g]
  mu <- plogis(0.3 + 0.5 * x); m <- qlogis(mu)
  u <- runif(n)
  y <- ifelse(u < plogis(xi - m), 0, ifelse(u >= plogis(xi + kap - m), 1,
              rbeta(n, mu * 6, (1 - mu) * 6)))
  d <- data.frame(y, x, g)
  cat(sprintf("\nseed %d: rows at 0 %d, at 1 %d\n", seed, sum(y == 0), sum(y == 1)))
  if (any(y == 0)) { cat("  has a 0, skipped\n"); next }
  ws <- character(0)
  f <- withCallingHandlers(frm(bf(y ~ x, kappa ~ 1 + (1 | g)), family = ordbeta(), data = d),
    warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(mm) invokeRestart("muffleMessage"))
  cat("  ordbeta warning:", any(grepl("^ordbeta:", ws)), "; other warnings:",
      sum(!grepl("^ordbeta:", ws)), "\n")
  sp <- summary(f)$spec_pars
  cat(sprintf("  free fit: xi %.3f (SE %.3f), logLik %.4f\n", sp["xi", 1], sp["xi", 2],
              as.numeric(logLik(f))))
  print(VarCorr(f)$g$sd[, 1:2])
  for (xv in c(-6, -12, -24, -48, -96, -192, -384)) {
    fo <- eval(parse(text = sprintf("bf(y ~ x, kappa ~ 1 + (1 | g), xi = %g)", xv)))
    fk <- q(tryCatch(frm(fo, family = ordbeta(), data = d), error = function(e) NULL))
    if (!is.null(fk)) cat(sprintf("  xi held %5g: logLik %.4f\n", xv, as.numeric(logLik(fk))))
  }
}
cat("DONE\n")
