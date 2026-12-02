# Lane gp, 6403: predict()'s draw of an exact gp() field under REML = TRUE
# and profile = TRUE against the ML route, on the data of
# dev/gpfield-predict-brms.R (30 rows, set.seed(9200), y = 2 sin(x) +
# N(0, 0.2)). brms 2.23.0's sds there (dev/gpfield-findings.md, 1919):
# x 5.5 0.242, 10.5 0.633, 12 2.188, 15 3.373, 60 3.612.
# Each route: predict(newdata, ndraws = 4000) after set.seed(1), and the
# same with gp_field_draw_plan() forced to NULL (the first-order z draw),
# and fitted() at the fit's own rows 5 and 15.
# Args: arm (base|lane) [family: gaussian|poisson]
args <- commandArgs(TRUE)
arm <- if (length(args)) args[1] else "base"
fam <- if (length(args) > 1) args[2] else "gaussian"
libs <- c("C:/Users/adf44/source/r/rellib-r24",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/rellib-r25", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
set.seed(9200)
n <- 30
d <- data.frame(x = sort(stats::runif(n, 0, 10)))
if (fam == "gaussian") {
  d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
  family <- gaussian()
} else {
  d$y <- stats::rpois(n, exp(1 + sin(d$x)))
  family <- poisson()
}
nd <- data.frame(x = c(5.5, 10.5, 12, 15, 60, d$x[5], d$x[15]))
real_plan <- ns$gp_field_draw_plan
put <- function(f) {
  unlockBinding("gp_field_draw_plan", ns)
  assign("gp_field_draw_plan", f, envir = ns)
  lockBinding("gp_field_draw_plan", ns)
}
quiet <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage"))
  attr(v, "w") <- w
  v
}
routes <- list(ml = list(), reml = list(REML = TRUE),
               profile = list(control = frmtmb_control(profile = TRUE)))
for (rt in names(routes)) {
  a <- c(list(bf(y ~ gp(x)), data = d, family = family), routes[[rt]])
  fit <- tryCatch(quiet(do.call(frm, a)), error = function(e) e)
  if (inherits(fit, "error")) { cat(rt, "ERROR", conditionMessage(fit), "\n"); next }
  cat(sprintf("FIT %s ll %.6f REML %s profile %s theta %s betad %s w [%s]\n", rt,
              as.numeric(logLik(fit)), isTRUE(fit$REML), isTRUE(fit$control$profile),
              paste(signif(fit$estimates$theta, 6), collapse = ","),
              paste(signif(fit$estimates$betad %||% NA_real_, 6), collapse = ","),
              paste(attr(fit, "w"), collapse = ",")))
  cat("plan NULL:", is.null(real_plan(fit, ns$gp_drawn_b(fit))), "\n")
  for (pl in c("own", "first")) {
    if (pl == "first") put(function(fit, gov) NULL)
    set.seed(1)
    t0 <- proc.time()[[3]]
    p <- quiet(predict(fit, newdata = nd, summary = FALSE, ndraws = 4000))
    el <- proc.time()[[3]] - t0
    set.seed(1)
    fv <- p
    put(real_plan)
    cat(sprintf("PRED %s %-5s sd %s | at rows 5,15 %s | wall %.2f w [%s]\n", rt, pl,
                paste(sprintf("%.3f", apply(p, 2, stats::sd)), collapse = " "),
                paste(sprintf("%.3f", apply(fv[, 6:7], 2, stats::sd)), collapse = " "),
                el, paste(unique(c(attr(p, "w"), attr(fv, "w"))), collapse = ",")))
  }
}
cat("DONE\n")
