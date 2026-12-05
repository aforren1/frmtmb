# Lane ordinal, fix round 1: dev/reviews/ordinal-rv-cmp.R writing to
# dev/ordinal-r87-out/rv instead of the review's own output directory.
# Reviewer: base (0.86.0) vs lane build, ordinary-range objective value
# and gradient for ordinal, binomial-type and simplex families.
# Usage: RV_ARM=base|lane Rscript dev/reviews/ordinal-rv-cmp.R
arm <- Sys.getenv("RV_ARM", "base")
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "lib: frmtmb", format(packageVersion("frmtmb")),
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
out <- "dev/ordinal-r87-out/rv"

set.seed(20261203)
n <- 400
d <- data.frame(x = rnorm(n), z = rnorm(n),
                g = factor(sample(c("a", "b"), n, TRUE)))
u <- rlogis(n) + 0.8 * d$x
d$y <- 1L + (u > -1) + (u > 0.3) + (u > 1.5)
d$yh <- ifelse(runif(n) < plogis(-1 + 0.5 * d$z), 0L, d$y)
d$yb <- rbinom(n, 1, plogis(0.3 + 0.7 * d$x))
d$yn <- rbinom(n, 10, plogis(0.3 + 0.7 * d$x))
d$yzi <- ifelse(runif(n) < 0.3, 0L, d$yn)
d$yp <- ifelse(runif(n) < 0.3, 0L, rpois(n, exp(0.5 + 0.3 * d$x)))
d$ybeta <- rbeta(n, 2 * plogis(0.2 + 0.5 * d$x) * 5,
                 2 * (1 - plogis(0.2 + 0.5 * d$x)) * 5)
P <- t(apply(cbind(0, 0.5 * d$x, -0.3 + 0.2 * d$x, 0.4), 1,
             function(e) exp(e) / sum(exp(e))))
d$Y <- t(apply(P, 1, function(p) rmultinom(1, 12, p)))
colnames(d$Y) <- paste0("c", 1:4)
G <- t(apply(P, 1, function(p) {
  g <- rgamma(4, 6 * p)
  g <- pmax(g, 1e-3)
  g / sum(g)
}))
d$S <- G
colnames(d$S) <- paste0("s", 1:4)
d$cat <- factor(apply(P, 1, function(p) sample(1:4, 1, prob = p)))
d$tr <- 10L
d$tot <- rowSums(d$Y)

links <- c("logit", "probit", "probit_approx", "cloglog", "cauchit", "softit")
specs <- list()
# the family call is kept unevaluated, with the loop variables' values
# substituted in, so a link a family refuses is recorded, not fatal
add <- function(id, f, fam) {
  e <- substitute(fam)
  e <- do.call(substitute, list(e, list(lk = get0("lk", parent.frame()),
                                        F = as.name(get0("fn", parent.frame(),
                                                         ifnotfound = "x")))))
  specs[[id]] <<- list(f = f, fam = e)
}
for (fn in c("cumulative", "sratio", "cratio", "acat")) {
  for (lk in links) {
    F <- get(fn)
    add(paste(fn, lk, "plain"), bf(y ~ x), F(lk))
    add(paste(fn, lk, "disc"), bf(y ~ x, disc ~ 0 + z), F(lk))
    add(paste(fn, lk, "cs"), bf(y ~ cs(x)), F(lk))
    add(paste(fn, lk, "gr"), bf(y | thres(gr = g) ~ x), F(lk))
    add(paste(fn, lk, "grdisc"), bf(y | thres(gr = g) ~ x, disc ~ 0 + z), F(lk))
  }
}
for (lk in links) {
  add(paste("hurdle_cumulative", lk, "plain"), bf(yh ~ x, hu ~ z),
      hurdle_cumulative(lk))
  add(paste("hurdle_cumulative", lk, "disc"), bf(yh ~ x, disc ~ 0 + z),
      hurdle_cumulative(lk))
  add(paste("hurdle_cumulative", lk, "cs"), bf(yh ~ cs(x), hu ~ z),
      hurdle_cumulative(lk))
  add(paste("hurdle_cumulative", lk, "gr"), bf(yh | thres(gr = g) ~ x),
      hurdle_cumulative(lk))
}
add("mix cum logit+probit", bf(y ~ x), mixture(cumulative(), cumulative("probit")))
add("mix cum+sratio", bf(y ~ x), mixture(cumulative(), sratio()))
add("mix acat cloglog+cratio cauchit", bf(y ~ x),
    mixture(acat("cloglog"), cratio("cauchit")))
for (lk in c("logit", "probit", "cloglog", "cauchit")) {
  add(paste("bernoulli", lk), bf(yb ~ x), bernoulli(lk))
  add(paste("binomial", lk), bf(yn | trials(tr) ~ x), binomial(lk))
  add(paste("zib", lk), bf(yzi | trials(tr) ~ x, zi ~ z),
      zero_inflated_binomial(lk))
  add(paste("beta", lk), bf(ybeta ~ x), Beta(lk))
  add(paste("zip zi", lk), bf(yp ~ x, zi ~ z),
      zero_inflated_poisson(link_zi = lk))
  add(paste("hurdle_poisson hu", lk), bf(yp ~ x, hu ~ z),
      hurdle_poisson(link_hu = lk))
}
add("categorical", bf(cat ~ x), categorical())
add("multinomial", bf(Y | trials(tot) ~ x), multinomial())
add("dirichlet", bf(S ~ x), dirichlet())
add("dirichlet_multinomial", bf(Y | trials(tot) ~ x), dirichlet_multinomial())

res <- list()
for (id in names(specs)) {
  s <- specs[[id]]
  r <- tryCatch({
    o <- suppressWarnings(suppressMessages(
      frm(s$f, data = d, family = eval(s$fam), dry_run = "objective")))
    obj <- o$obj
    p0 <- obj$par
    pts <- list(p0, p0 + 0.2 * sin(seq_along(p0)),
                p0 - 0.3 * cos(seq_along(p0) * 1.7))
    list(fn = vapply(pts, function(p) as.numeric(obj$fn(p)), 0),
         gr = lapply(pts, function(p) as.numeric(obj$gr(p))))
  }, error = function(e) list(err = conditionMessage(e)))
  res[[id]] <- r
  cat(sprintf("%-40s %s\n", id,
              if (!is.null(r$err)) paste("ERR", substr(r$err, 1, 80)) else
                paste(format(r$fn, digits = 12), collapse = " ")))
}
saveRDS(res, file.path(out, paste0("cmp-", arm, ".rds")))
cat("DONE cmp", arm, "\n")
