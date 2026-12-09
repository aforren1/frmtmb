# Reviewer run for the dstarts MEDIUM "nested quadrature escapes do not
# re-anchor the rule". A skew_normal fit over (1 | ga/gb) with
# quadrature = TRUE, started at alpha = 0 (the declared stationary point),
# so escape_stationary() must move it on the nested route. After the fit,
# the rule is re-anchored at the reported estimate (quad_nest_fit()'s own
# freeze(), captured by trace()) and its value and gradient there are
# compared with what the fit reports.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(frmtmb)
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
sim <- function(seed) {
  set.seed(seed)
  ng <- 12; nt <- 8; n <- ng * nt
  d <- data.frame(ga = factor(rep(seq_len(ng), each = nt)),
                  gb = factor(rep(c("i", "ii"), length.out = n)),
                  x = rnorm(n))
  ab <- interaction(d$ga, d$gb, drop = TRUE)
  d$eta <- 0.2 + 0.5 * d$x + rnorm(ng, 0, 0.7)[d$ga] + rnorm(nlevels(ab), 0, 0.6)[ab]
  d$y <- d$eta + RTMBdist::rskewnorm2(n, 0, 1, 5)
  d
}
QN <- new.env()
trace("quad_nest_fit", where = ns, print = FALSE,
      exit = quote(assign("env", environment(), envir = QN)))
ESC <- new.env(); ESC$n <- 0L; ESC$moved <- 0
trace("escape_stationary", where = ns, print = FALSE,
      exit = quote({
        ESC$n <- ESC$n + 1L
        r <- returnValue()
        if (!is.null(r)) ESC$moved <- max(ESC$moved, max(abs(r$par - opt$par)))
        ESC$last_in <- opt$objective; ESC$last_out <- r$objective
      }))
for (seed in c(20261209, 20261210, 20261211, 20261212, 20261213)) {
  d <- sim(seed)
  tpl <- par_template(bf(y ~ x + (1 | ga / gb)), data = d, family = skew_normal())
  a_comp <- grep("alpha", names(unlist(lapply(tpl, function(z) names(z)))), value = TRUE)
  # put every alpha coefficient at 0
  st <- unclass(tpl)
  for (cp in names(st)) {
    nm <- names(st[[cp]])
    if (!is.null(nm)) st[[cp]][grepl("alpha", nm)] <- 0
  }
  ESC$n <- 0L; ESC$moved <- 0
  t0 <- proc.time()[[3]]
  fit <- withCallingHandlers(
    frm(bf(y ~ x + (1 | ga / gb)), data = d, family = skew_normal(),
        quadrature = TRUE, start = st),
    warning = function(w) {
      cat("  warning [", paste(class(w), collapse = "/"), "]: ",
          substr(conditionMessage(w), 1, 160), "\n", sep = "")
      invokeRestart("muffleWarning")
    })
  el <- proc.time()[[3]] - t0
  e <- QN$env
  par <- fit$opt$par
  fz <- e$freeze(par, FALSE)
  units <- fit$par_units %||% 1
  g_re <- max(abs(fz$obj$gr(par) * units))
  g_rep <- max(abs(fit$obj$gr(par) * units))
  # the nested route's own answer from the reported point: a refit
  # started there re-anchors in its rounds
  st2 <- fit$estimates
  fit2 <- suppressWarnings(frm(bf(y ~ x + (1 | ga / gb)), data = d,
                               family = skew_normal(), quadrature = TRUE,
                               start = st2[setdiff(names(st2), "b")]))
  ai <- grep("alpha", names(par))
  cat(sprintf(paste0("seed %d: %.1fs nested=%s escapes=%d moved=%.3g alpha=%s\n",
                     "  reported objective      %.10f  (grad on fit tape %.3g)\n",
                     "  re-anchored at estimate %.10f  (grad %.3g)  diff %.3g\n",
                     "  refit from estimate     %.10f  alpha=%s  diff to reported %.3g\n",
                     "  anchor rounds of fit: %s settled=%s; stationary_escape: %s\n"),
              seed, el, !is.null(fit$quad_nested), ESC$n, ESC$moved,
              paste(format(par[ai], digits = 4), collapse = ","),
              fit$opt$objective, g_rep, fz$value, g_re, fit$opt$objective - fz$value,
              fit2$opt$objective, paste(format(fit2$opt$par[grep("alpha", names(fit2$opt$par))], digits = 4), collapse = ","),
              fit$opt$objective - fit2$opt$objective,
              fit$quad_nested$rounds, fit$quad_nested$settled,
              paste(names(fit$opt$stationary_escape), format(unlist(fit$opt$stationary_escape), digits = 4), sep = "=", collapse = " ")))
}
untrace("quad_nest_fit", where = ns); untrace("escape_stationary", where = ns)
cat("done\n")
