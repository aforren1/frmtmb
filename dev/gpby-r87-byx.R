# Lane gpby (round of 2026-12-03), item 1: why brms_fixed_fit() (the test
# helper) cannot start brms at frmtmb's estimates on
# y ~ gp(x, by = g) + gp(x) (exact), where y ~ gp(x) + gp(x, by = g) works
# (dev/gpby-r87-out/pred2-before.log). Prints the Stan line rstan names and
# the lengths of the translated parameters against the declared ones.
#   Rscript dev/gpby-r87-byx.R
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(FRMTMB_STAN_CACHE = normalizePath("dev/stan-cache"))
suppressMessages({library(testthat); library(frmtmb)})
for (h in c("helper-brms.R", "helper-brms-methods.R")) {
  sys.source(file.path("tests/testthat", h), envir = globalenv())
}
cs_entry <- frmtmb:::cs_entry
coef_b <- frmtmb:::coef_b
set.seed(19790)
n <- 90
invisible(runif(n)); invisible(runif(n)); invisible(rnorm(n))
xg <- seq(0, 10, by = 1.25)
zg <- seq(0.5, 9.5, by = 1.5)
de <- data.frame(x = sample(xg, n, TRUE), z = sample(zg, n, TRUE),
                 g = factor(rep(c("a", "b", "c"), length.out = n)))
de$y <- 1 + sin(2.5 * de$x) * c(1, -1, 0.5)[de$g] +
  0.8 * cos(2.5 * de$z) + rnorm(n, 0, 0.3)
for (form in c("y ~ gp(x) + gp(x, by = g)", "y ~ gp(x, by = g) + gp(x)")) {
  fo <- as.formula(form)
  fit <- suppressWarnings(frm(bf(fo), data = de))
  bks <- Filter(function(b) b$covstruct == "gp", fit$frame$re_blocks)
  cat("==", form, "\n  frmtmb blocks:",
      paste(vapply(bks, function(b) paste0(b$label, "[", b$dim, "]"), ""),
            collapse = " "), "\n")
  cat("  term keys:", paste(vapply(bks, function(b) {
    gsub("\r", "|", b$gp_brms$term)
  }, ""), collapse = " ; "), "\n")
  prior <- brms_flat_prior(brms::bf(fo), data = de, family = gaussian())
  code <- brms::make_stancode(brms::bf(fo), data = de, family = gaussian(),
                              prior = prior)
  sdat <- brms_standata(brms::bf(fo), data = de, family = gaussian(),
                        prior = prior)
  cat("  sdat:", paste(grep("^(NBgp|Kgp|Mgp)_", names(sdat), value = TRUE),
                       unlist(sdat[grep("^(NBgp|Kgp|Mgp)_", names(sdat))]),
                       sep = "=", collapse = " "), "\n")
  scaffold <- suppressMessages(brms::brm(brms::bf(fo), data = de,
                                         family = gaussian(), prior = prior,
                                         empty = TRUE))
  pars <- stan_pars_from_fit(fit, sdat, code, scaffold$ranef)
  cat("  translated:", paste(names(pars), vapply(pars, function(v) {
    paste(dim(as.array(v)), collapse = "x")
  }, ""), sep = ":", collapse = " "), "\n")
  cl <- strsplit(code, "\n")[[1]]
  cat("  Stan line 73:", cl[73], "\n")
  cat("  parameters block:\n")
  pb <- grep("^parameters", cl)
  cat(paste0("    ", cl[pb:(pb + 12)]), sep = "\n")
}
# the init, read back by rstan against the program's own dimensions
fo <- y ~ gp(x, by = g) + gp(x)
fit <- suppressWarnings(frm(bf(fo), data = de))
prior <- brms_flat_prior(brms::bf(fo), data = de, family = gaussian())
code <- brms::make_stancode(brms::bf(fo), data = de, family = gaussian(),
                            prior = prior)
sdat <- brms_standata(brms::bf(fo), data = de, family = gaussian(),
                      prior = prior)
scaffold <- suppressMessages(brms::brm(brms::bf(fo), data = de,
                                       family = gaussian(), prior = prior,
                                       empty = TRUE))
pars <- stan_pars_from_fit(fit, sdat, code, scaffold$ranef)
str(pars)
cat("Nsubgp_1", sdat$Nsubgp_1, "Nsubgp_2", sdat$Nsubgp_2, "\n")
