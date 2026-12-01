# Short review of lane smoothsd, fix round 1.
# (A) f11reml seeds 2 and 3: the run up moves them. The fit with the
#     refit on, with it mocked off (sd_up_escape() then acts), with both
#     mocked off (the raw stop), and the many-start reference under REML
#     (minus the objective, which is what REML maximizes).
# (B) smooth_sd_refit = FALSE against the refit mocked off: identical
#     par, objective, estimates, SEs and warnings.
# Lane build. Usage: Rscript <this>
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
ssr <- ns$smooth_sd_refit
sue <- ns$sd_up_escape
mock <- function(ssr_on, sue_on) {
  utils::assignInNamespace("smooth_sd_refit",
                           if (ssr_on) ssr else function(...) NULL, "frmtmb")
  utils::assignInNamespace("sd_up_escape",
                           if (sue_on) sue else function(...) NULL, "frmtmb")
}
fo <- bf(y ~ s(x1), sigma ~ s(x2))
cat("(A) f11reml\n")
for (seed in c(2, 3)) {
  d <- f11_data(seed)
  out <- list()
  for (arm in c("on", "ssr_off", "both_off")) {
    mock(arm == "on", arm != "both_off")
    f <- frm(fo, data = d, REML = TRUE)
    out[[arm]] <- f
    cat(sprintf(paste0("seed %d %-8s -obj %.10f ll %.10f theta %s ssr %s ",
                       "sd_escape %s code %d\n"), seed, arm,
                -f$opt$objective, llv(tt(f)),
                paste(sprintf("%.4f", f$estimates$theta), collapse = " "),
                format(f$opt$smooth_sd_refit$gain %||% NA, digits = 6),
                format(f$opt$sd_escape %||% NA, digits = 6),
                f$opt$convergence))
  }
  mock(TRUE, TRUE)
  best <- -Inf
  for (st in list(c(-10, 0), c(0, -10), c(-10, -10), c(0, 0), c(-3, -3),
                  c(1, 1), c(-10, -1), c(-1, -10))) {
    g <- tt(frm(fo, data = d, REML = TRUE, start = list(theta = st)))
    if (!iserr(g)) best <- max(best, -g$opt$objective)
  }
  cat(sprintf("seed %d REML reference -obj %.10f; on - ref %.3g; on - ssr_off %.3g\n",
              seed, best, -out$on$opt$objective - best,
              out$ssr_off$opt$objective - out$on$opt$objective))
}
cat("(B) smooth_sd_refit = FALSE against the mocked-off refit\n")
src <- readLines("dev/reviews/smoothsd-review-designs.R")
i0 <- grep("^rv_design <- function", src)
i1 <- grep("^for \\(seed in seeds\\)", src) - 1L
eval(parse(text = src[i0:i1]))
cases <- list(
  list("f11 5", fo, f11_data(5), list()),
  list("f11 46", fo, f11_data(46), list()),
  list("f11reml 2", fo, f11_data(2), list(REML = TRUE)),
  list("f11 5 y*100", fo, within(f11_data(5), y <- y * 100), list()),
  list("smre 20", bf(y ~ s(x) + (1 | g)), rv_design("smre", 20)$d, list()),
  list("musig2 10", bf(y ~ s(x), sigma ~ s(x)), rv_design("musig2", 10)$d,
       list()))
for (cs in cases) {
  mock(FALSE, TRUE)
  f0 <- tt(do.call(frm, c(list(cs[[2]], data = cs[[3]]), cs[[4]])))
  mock(TRUE, TRUE)
  ctl <- frmtmb_control(smooth_sd_refit = FALSE)
  f1 <- tt(do.call(frm, c(list(cs[[2]], data = cs[[3]]), cs[[4]],
                          list(control = ctl))))
  f2 <- tt(do.call(frm, c(list(cs[[2]], data = cs[[3]]), cs[[4]])))
  same <- identical(f0$opt$par, f1$opt$par) &&
    identical(f0$opt$objective, f1$opt$objective) &&
    identical(f0$estimates, f1$estimates) &&
    identical(suppressWarnings(sqrt(diag(vcov(f0)))),
              suppressWarnings(sqrt(diag(vcov(f1))))) &&
    identical(attr(f0, "w"), attr(f1, "w"))
  cat(sprintf(paste0("%-12s FALSE identical to mocked-off %s; ll off %.6f ",
                     "FALSE %.6f TRUE %.6f; FALSE short of TRUE by %.4g\n"),
              cs[[1]], same, llv(f0), llv(f1), llv(f2), llv(f2) - llv(f1)))
}
# the flag survives refit() and the bootstrap's control
f <- frm(fo, data = f11_data(5),
         control = frmtmb_control(smooth_sd_refit = FALSE))
r <- refit(f, newresp = f11_data(5)$y)
cat("refit() of a FALSE fit keeps FALSE:", isFALSE(r$control$smooth_sd_refit),
    " ll", llv(tt(r)), "\n")
