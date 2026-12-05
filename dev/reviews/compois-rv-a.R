# Reviewer probe A (lane compois): every family spelling and fit path,
# mean form (compois) vs mode form (com_poisson).
.libPaths(c("C:/Users/adf44/source/r/wt-compois-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "brms", format(packageVersion("brms")),
    "frmtmb", format(packageVersion("frmtmb")), "\n")
tc <- function(expr) tryCatch(expr, error = function(e) paste("ERROR:", conditionMessage(e)),
                              warning = function(w) paste("WARNING:", conditionMessage(w)))
desc <- function(f) {
  if (is.character(f)) return(f)
  sprintf("family=%s dpars=%s links=%s mean(3,2)=%s", f$family,
          paste(f$dpars, collapse = ","),
          paste(vapply(f$links, function(l) l$name, ""), collapse = ","),
          format(f$post$mean_fn(setNames(list(3, 2), f$dpars), list()), digits = 6))
}
cat("\n== spellings\n")
sp <- list(
  'compois()' = quote(compois()),
  'compois' = quote(frmtmb:::as_frmtmb_family(compois)),
  'compois(link_nu="identity")' = quote(compois(link_nu = "identity")),
  '"compois"' = quote(frmtmb:::as_frmtmb_family("compois")),
  '"COMPOIS"' = quote(frmtmb:::as_frmtmb_family("COMPOIS")),
  'c("compois","sqrt")' = quote(frmtmb:::as_frmtmb_family(c("compois", "sqrt"))),
  'brmsfamily("compois")' = quote(brmsfamily("compois")),
  'brmsfamily("compois",link_nu="softplus")' = quote(brmsfamily("compois", link_nu = "softplus")),
  'brmsfamily("compois",link_shape="log")' = quote(brmsfamily("compois", link_shape = "log")),
  '"com_poisson"' = quote(frmtmb:::as_frmtmb_family("com_poisson")),
  '"COM_Poisson"' = quote(frmtmb:::as_frmtmb_family("COM_Poisson")),
  'c("com_poisson","identity")' = quote(frmtmb:::as_frmtmb_family(c("com_poisson", "identity"))),
  'brmsfamily("com_poisson")' = quote(brmsfamily("com_poisson")),
  'brmsfamily("com_poisson",link_shape="identity")' = quote(brmsfamily("com_poisson", link_shape = "identity")),
  'brmsfamily("com_poisson",link_nu="log")' = quote(brmsfamily("com_poisson", link_nu = "log")),
  'brms::brmsfamily("com_poisson")' = quote(frmtmb:::as_frmtmb_family(brms::brmsfamily("com_poisson"))),
  'brms::brmsfamily("com_poisson",link_shape="softplus")' = quote(frmtmb:::as_frmtmb_family(brms::brmsfamily("com_poisson", link_shape = "softplus"))),
  'brms:::com_poisson(link="sqrt")' = quote(frmtmb:::as_frmtmb_family(brms:::com_poisson(link = "sqrt"))),
  'glmmTMB::compois()' = quote(frmtmb:::as_frmtmb_family(glmmTMB::compois())),
  'frmtmb:::family_ctor("com_poisson")()' = quote(frmtmb:::family_ctor("com_poisson")()),
  'exists com_poisson in frmtmb ns' = quote(exists("com_poisson", envir = asNamespace("frmtmb"), inherits = FALSE))
)
for (nm in names(sp)) {
  r <- tc(eval(sp[[nm]]))
  cat(sprintf("%-55s %s\n", nm, if (is.logical(r)) r else desc(r)))
}

cat("\n== fits\n")
set.seed(1)
n <- 400
x <- rnorm(n); z <- rnorm(n)
mu <- exp(1.3 + 0.3 * x); sh <- exp(0.4 - 0.3 * z)
y <- vapply(seq_len(n), function(i) {
  k <- 0:300; lw <- sh[i] * (k * log(mu[i]) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
d <- data.frame(y, x, z, y2 = rpois(n, 3), g = factor(sample(letters[1:5], n, TRUE)))
fdesc <- function(fit) {
  if (is.character(fit)) return(fit)
  fe <- fixef(fit)
  sprintf("family=%s coefs=%s ll=%.6f", paste(unique(vapply(fit$spec$responses,
    function(r) if (!is.null(r$family$mix)) paste0("mix(", paste(vapply(r$family$mix$comps %||% r$family$components %||% list(), function(c) c$family, ""), collapse = "+"), ")") else r$family$family, "")), collapse = "/"),
    paste(rownames(fe), collapse = ","), as.numeric(logLik(fit)))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
fits <- list()
fits$c_str <- tc(frm(y ~ x, family = "compois", data = d))
fits$c_ctor <- tc(frm(y ~ x, family = compois(), data = d))
fits$c_bare <- tc(frm(y ~ x, family = compois, data = d))
fits$c_bf <- tc(frm(bf(y ~ x, nu ~ z) + compois(), data = d))
fits$c_bf_shape <- tc(frm(bf(y ~ x, shape ~ z) + compois(), data = d))
fits$p_str <- tc(frm(y ~ x, family = "com_poisson", data = d))
fits$p_bf <- tc(frm(bf(y ~ x, shape ~ z), family = brmsfamily("com_poisson"), data = d))
fits$p_bf_nu <- tc(frm(bf(y ~ x, nu ~ z), family = brmsfamily("com_poisson"), data = d))
fits$p_brmsobj <- tc(frm(bf(y ~ x, shape ~ z), family = brms::brmsfamily("com_poisson"), data = d))
fits$p_plus_brmsobj <- tc(frm(bf(y ~ x, shape ~ z) + brms::brmsfamily("com_poisson"), data = d))
fits$glmm_obj <- tc(frm(y ~ x, family = glmmTMB::compois(), data = d))
for (nm in names(fits)) cat(sprintf("%-16s %s\n", nm, fdesc(fits[[nm]])))

cat("\n== the two families reach different maxima with a slope (expected) and the same with an intercept\n")
a1 <- frm(y ~ 1, family = compois(), data = d); a2 <- frm(y ~ 1, family = "com_poisson", data = d)
cat(sprintf("intercept-only ll: compois %.8f com_poisson %.8f\n", logLik(a1), logLik(a2)))
cat(sprintf("slope ll: compois %.8f com_poisson %.8f\n", logLik(fits$c_str), logLik(fits$p_str)))

cat("\n== nl\n")
nl1 <- tc(frm(bf(y ~ exp(a + b * x), a + b ~ 1, nl = TRUE), family = compois(), data = d,
              start = list(a = 1, b = 0)))
nl2 <- tc(frm(bf(y ~ exp(a + b * x), a + b ~ 1, nl = TRUE), family = brmsfamily("com_poisson"), data = d,
              start = list(a = 1, b = 0)))
cat("nl compois:", fdesc(nl1), "\n"); cat("nl com_poisson:", fdesc(nl2), "\n")
if (!is.character(nl1)) cat(sprintf("nl vs lin ll compois %.3e com_poisson %.3e\n",
  as.numeric(logLik(nl1)) - as.numeric(logLik(fits$c_str)),
  if (!is.character(nl2)) as.numeric(logLik(nl2)) - as.numeric(logLik(fits$p_str)) else NA))

cat("\n== mvbf\n")
mv <- tc(frm(mvbf(bf(y ~ x, family = compois()), bf(y2 ~ x, family = brmsfamily("com_poisson"))), data = d))
if (!is.character(mv)) {
  cat("mv families:", vapply(mv$spec$responses, function(r) r$family$family, ""), "\n")
  cat("mv ll", as.numeric(logLik(mv)), " sum of univariate",
      as.numeric(logLik(fits$c_str)) + as.numeric(logLik(frm(y2 ~ x, family = "com_poisson", data = d))), "\n")
} else cat(mv, "\n")

cat("\n== mixture\n")
mx <- tc(mixture(compois(), brmsfamily("com_poisson")))
if (!is.character(mx)) {
  cat("mixture class:", class(mx), "\n")
  str(lapply(mx[intersect(names(mx), c("dpars"))], identity))
  cmp <- mx$mix$comps %||% mx$mix$components %||% mx$components
  if (!is.null(cmp)) cat("components:", vapply(cmp, function(c) c$family, ""), "\n")
} else cat(mx, "\n")
mx2 <- tc(mixture("compois", "com_poisson"))
if (!is.character(mx2)) cat("mixture by name dpars:", paste(mx2$dpars, collapse = ","), "\n") else cat(mx2, "\n")
mxfit <- tc(frm(bf(y ~ 1) + mixture(compois(), compois()), data = d))
cat("mixture(compois, compois) fit:", if (is.character(mxfit)) mxfit else paste(rownames(fixef(mxfit)), collapse = ","), "\n")
mxfit2 <- tc(frm(bf(y ~ 1) + mixture(brmsfamily("com_poisson"), brmsfamily("com_poisson")), data = d))
cat("mixture(com_poisson x2) fit:", if (is.character(mxfit2)) mxfit2 else paste(rownames(fixef(mxfit2)), collapse = ","), "\n")
bmx <- tc(frm(bf(y ~ 1) + brms::mixture("com_poisson", "com_poisson"), data = d))
cat("brms::mixture(com_poisson x2) fit:", if (is.character(bmx)) bmx else paste(rownames(fixef(bmx)), collapse = ","), "\n")

cat("\n== update / refit / saveRDS\n")
f0 <- fits$p_bf
u1 <- tc(update(f0, . ~ . + g))
cat("update formula com_poisson:", fdesc(u1), "\n")
u2 <- tc(update(fits$c_bf, . ~ . + g))
cat("update formula compois:", fdesc(u2), "\n")
u3 <- tc(update(fits$c_str, family = "com_poisson"))
cat("update family -> com_poisson:", fdesc(u3), "\n")
u4 <- tc(update(fits$p_str, family = compois()))
cat("update family -> compois:", fdesc(u4), "\n")
r1 <- tc(refit(fits$c_str, newresp = d$y2))
cat("refit compois:", fdesc(r1), "\n")
r2 <- tc(refit(fits$p_str, newresp = d$y2))
cat("refit com_poisson:", fdesc(r2), "\n")
tf <- tempfile(fileext = ".rds")
saveRDS(list(c = fits$c_bf, p = fits$p_bf), tf)
ld <- readRDS(tf)
nd <- data.frame(x = c(-1, 0, 1), z = c(0, 0.5, -0.5), g = "a")
fc0 <- fitted(fits$c_bf, newdata = nd); fc1 <- fitted(ld$c, newdata = nd)
fp0 <- fitted(fits$p_bf, newdata = nd); fp1 <- fitted(ld$p, newdata = nd)
cat("readRDS fitted identical: compois", identical(fc0, fc1), " com_poisson", identical(fp0, fp1), "\n")
# fitted of com_poisson is the mode-form mean at its own dpars
lp <- fixef(fits$p_bf)[, "Estimate"]
mu_hat <- exp(lp["Intercept"] + lp["x"] * nd$x); sh_hat <- exp(lp["shape_Intercept"] + lp["shape_z"] * nd$z)
ref_mean <- mapply(function(m, s) { k <- 0:3000; lw <- s * (k * log(m) - lgamma(k + 1)); p <- exp(lw - max(lw)); sum(k * p) / sum(p) }, mu_hat, sh_hat)
cat("com_poisson fitted vs mode-form mean:", format(max(abs(fp0[, 1] / ref_mean - 1)), digits = 3), "\n")
lc <- fixef(fits$c_bf)[, "Estimate"]
cat("compois fitted vs exp(eta):", format(max(abs(fc0[, 1] / exp(lc["Intercept"] + lc["x"] * nd$x) - 1)), digits = 3), "\n")
pr <- tc(predict(ld$p, newdata = nd, ndraws = 2000))
cat("predict on loaded com_poisson:", if (is.character(pr)) pr else paste(format(pr[, 1], digits = 4), collapse = " "), " fitted", paste(format(fp0[, 1], digits = 4), collapse = " "), "\n")
pr2 <- tc(predict(ld$c, newdata = nd, ndraws = 2000))
cat("predict on loaded compois:", if (is.character(pr2)) pr2 else paste(format(pr2[, 1], digits = 4), collapse = " "), " fitted", paste(format(fc0[, 1], digits = 4), collapse = " "), "\n")

cat("\n== simulate: draw mean vs fitted (z)\n")
for (nm in c("c_bf", "p_bf")) {
  f <- fits[[nm]]
  s <- simulate(f, nsim = 200, seed = 3)
  m <- rowMeans(as.matrix(s)); ft <- fitted(f)[, 1]
  cat(sprintf("%s: mean(draw mean - fitted) %.4f, its se %.4f\n", nm, mean(m - ft),
              sd(as.matrix(s) - ft) / sqrt(length(as.matrix(s)))))
}
cat("\n== residuals pearson\n")
cat("compois:", tc(format(sd(residuals(fits$c_bf, type = "pearson")[, 1]), digits = 4)), "\n")
cat("com_poisson:", tc(format(sd(residuals(fits$p_bf, type = "pearson")[, 1]), digits = 4)), "\n")
cat("DONE\n")
