# Review of lane routeb: why route (b) at the boundary is not taken on
# probe cases whose standardized twin gives the boundary message alone.
# Usage: Rscript dev/routeb-review-why.R lib
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
gen <- function(des, seed) {
  set.seed(seed)
  ng <- 25
  per <- 12
  g <- factor(rep(seq_len(ng), each = per))
  n <- ng * per
  z <- stats::rnorm(n)
  b0 <- stats::rnorm(ng, 0, 0.6)
  h <- factor(sample(1:10, n, TRUE))
  bh <- stats::rnorm(10, 0, 0.5)
  f <- factor(rep(c("a", "b"), length.out = ng))[g]
  x <- 1990 + 5 * z
  switch(des,
    negreml = data.frame(g = g, x = x,
      y = 1 + b0[g] - 0.7 * b0[g] * z + 0.2 * z + stats::rnorm(n)),
    pois = data.frame(g = g, x = x,
      y = stats::rpois(n, exp(0.5 + 0.7 * b0[g] + 0.35 * b0[g] * z +
                                0.2 * z))),
    binom = data.frame(g = g, x = x, n = 20L,
      y = stats::rbinom(n, 20, stats::plogis(0.7 * b0[g] + 0.5 * b0[g] * z))))
}
form <- list(negreml = y ~ x + (1 + x | g), pois = y ~ 1 + (1 + x | g),
             binom = y | trials(n) ~ 1 + (1 + x | g))
fam <- list(negreml = gaussian(), pois = poisson(), binom = binomial())
for (cs in list(list("negreml", 1), list("binom", 1), list("binom", 3),
                list("pois", 3))) {
  des <- cs[[1]]
  d <- gen(des, cs[[2]])
  reml <- des == "negreml"
  f <- suppressMessages(suppressWarnings(
    frm(form[[des]], data = d, family = fam[[des]], REML = reml)))
  fr <- frm(form[[des]], data = d, family = fam[[des]], REML = reml,
            dry_run = "frame")
  plan <- ns$autoscale_decide(fr, frmtmb_control(autoscale = TRUE), reml)
  pre <- ns$autoscale_prefit(f$spec, f$frame, f$bform, f$call,
                             REML = reml, start = NULL,
                             control = f$control, lower = NULL,
                             upper = NULL, prior = NULL,
                             quadrature = FALSE, plan = plan)
  s <- pre$fit
  gc <- as.numeric(ns$fit_outer_gr(s)) * (s$par_units %||% 1)
  snd <- tryCatch(ns$autoscale_fit_sound(s), error = function(e) NA)
  bnd <- tryCatch(ns$autoscale_fit_boundary(s), error = function(e) NA)
  an <- tryCatch(ns$se_fit_analysis(s, force = TRUE), error = function(e) NULL)
  ps <- tryCatch(ns$outer_from_template(pre$template, f$obj, f$frame),
                 error = function(e) NULL)
  th <- names(ps) == "theta"
  cat(sprintf(paste("%s seed %d | pre code %d (%s) converged %s classes [%s]",
                    "bstop %s gmax %.3g sound %s boundary %s | lost [%s] |",
                    "theta_c %s | theta_u(mapped) %s | clamp %.4g\n"),
              des, cs[[2]], s$opt$convergence, s$opt$message, pre$converged,
              paste(s$cache$conv_classes, collapse = ","),
              format(s$cache$se_boundary_stop), max(abs(gc)), snd,
              isTRUE(bnd), paste(names(an$lost), an$lost, collapse = ","),
              paste(signif(s$opt$par[names(s$opt$par) == "theta"], 4),
                    collapse = " "),
              paste(signif(ps[th], 4), collapse = " "),
              ns$se_cor_clamp_theta()))
}
cat("END\n")
