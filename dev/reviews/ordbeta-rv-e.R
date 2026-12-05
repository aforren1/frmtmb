# Review of lane ordbeta, probe E: in mixture(ordbeta, ordbeta), is a
# component's runaway cutpoint the supremum of the likelihood or an
# optimizer stop? Refit from the true cutpoints and compare logLik.
# Output: dev/reviews/ordbeta-rv-out/e.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
gen2 <- function(seed, n = 800) {
  set.seed(seed)
  x <- rnorm(n)
  z <- rbinom(n, 1, 0.45)
  mu <- ifelse(z == 1, plogis(-1.2 + 0.5 * x), plogis(1.2 + 0.5 * x))
  m <- qlogis(mu)
  v <- runif(n)
  y <- ifelse(v < plogis(-2.5 - m), 0, ifelse(v >= plogis(2.5 - m), 1,
              rbeta(n, mu * 15, (1 - mu) * 15)))
  data.frame(y = y, x = x)
}
q <- function(expr) suppressMessages(suppressWarnings(expr))
for (s in c(401, 403, 405, 406)) {
  d2 <- gen2(s)
  f <- q(frm(bf(y ~ x), family = mixture(ordbeta, ordbeta), data = d2))
  st <- par_template(f)
  if (s == 401) { cat("template:\n"); str(st) }
  sp <- summary(f)$spec_pars
  cat(sprintf("\nseed %d: default start logLik %.4f; xi %s kappa %s\n", s,
              as.numeric(logLik(f)),
              paste(round(sp[c("xi1", "xi2"), 1], 2), collapse = "/"),
              paste(round(sp[c("kappa1", "kappa2"), 1], 2), collapse = "/")))
  # start from the estimate, with both components' cutpoints at the truth
  est <- f$estimates
  bd <- est[["betad"]]
  nmd <- names(bd)
  if (is.null(nmd)) nmd <- rownames(f$estimates$betad)
  cat("betad names:", nmd, "\n")
  st2 <- st
  for (nm in names(st2)) if (!is.null(est[[nm]])) st2[[nm]] <- as.numeric(est[[nm]])
  bd2 <- as.numeric(bd)
  ix <- grep("^xi", nmd); ik <- grep("^kappa", nmd)
  bd2[ix] <- -2.5; bd2[ik] <- log(5)
  st2[["betad"]] <- bd2
  f2 <- tryCatch(q(frm(bf(y ~ x), family = mixture(ordbeta, ordbeta), data = d2,
                       start = st2)), error = function(e) {cat("refit error:", conditionMessage(e), "\n"); NULL})
  if (!is.null(f2)) {
    sp2 <- summary(f2)$spec_pars
    cat(sprintf("        truth-cutpoint start logLik %.4f; xi %s kappa %s\n",
                as.numeric(logLik(f2)),
                paste(round(sp2[c("xi1", "xi2"), 1], 2), collapse = "/"),
                paste(round(sp2[c("kappa1", "kappa2"), 1], 2), collapse = "/")))
  }
  # profile: hold the runaway component's kappa at a grid, others free
  kn <- c("kappa1", "kappa2")[which.max(sp[c("kappa1", "kappa2"), 1])]
  for (kv in c(5, 10, 20, 40)) {
    fo <- eval(parse(text = sprintf("bf(y ~ x, %s = %g)", kn, kv)))
    fk <- tryCatch(q(frm(fo, family = mixture(ordbeta, ordbeta), data = d2)),
                   error = function(e) NULL)
    if (!is.null(fk)) cat(sprintf("        %s held at %g: logLik %.4f\n", kn, kv,
                                  as.numeric(logLik(fk))))
  }
}
cat("DONE\n")
