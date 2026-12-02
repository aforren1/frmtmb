# Reviewer of lane gp, 6403: predict() draws of an exact gp() under ML,
# REML = TRUE and profile = TRUE, gaussian and poisson, data of
# dev/gp-reml-draw.R (30 rows, set.seed(9200)). For each route, predict(newdata,
# ndraws = 4000) under set.seed(s), s = 1..S, at x 5.5, 10.5, 12, 15, 60, and
# rows 5, 15; mean and sd over seeds of each column's draw sd, and wall time
# against the first-order draw (gp_field_draw_plan() mocked NULL).
# Then the draw cost at ndraws 1000, 4000, 16000 (REML, own vs first).
# Args: family S
args <- commandArgs(TRUE)
fam <- args[1]
S <- as.integer(args[2])
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
set.seed(9200)
n <- 30
d <- data.frame(x = sort(stats::runif(n, 0, 10)))
if (fam == "gaussian") {
  d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2); family <- gaussian()
} else {
  d$y <- stats::rpois(n, exp(1 + sin(d$x))); family <- poisson()
}
nd <- data.frame(x = c(5.5, 10.5, 12, 15, 60, d$x[5], d$x[15]))
real_plan <- ns$gp_field_draw_plan
put <- function(f) {
  unlockBinding("gp_field_draw_plan", ns)
  assign("gp_field_draw_plan", f, envir = ns)
  lockBinding("gp_field_draw_plan", ns)
}
q <- function(expr) suppressWarnings(suppressMessages(expr))
routes <- list(ml = list(), reml = list(REML = TRUE),
               profile = list(control = frmtmb_control(profile = TRUE)))
fits <- list()
for (rt in names(routes)) {
  fits[[rt]] <- q(do.call(frm, c(list(bf(y ~ gp(x)), data = d, family = family),
                                 routes[[rt]])))
  f <- fits[[rt]]
  cat(sprintf("FIT %s ll %.6f theta %s beta %s\n", rt, as.numeric(logLik(f)),
              paste(signif(f$estimates$theta, 6), collapse = ","),
              paste(signif(f$estimates$beta, 6), collapse = ",")))
}
for (rt in names(routes)) for (pl in c("own", "first")) {
  if (pl == "first") put(function(fit, gov) NULL)
  sds <- matrix(NA, S, nrow(nd)); mus <- sds; el <- 0
  for (s in seq_len(S)) {
    set.seed(s)
    t0 <- proc.time()[[3]]
    p <- q(predict(fits[[rt]], newdata = nd, summary = FALSE, ndraws = 4000))
    el <- el + proc.time()[[3]] - t0
    sds[s, ] <- apply(p, 2, sd); mus[s, ] <- colMeans(p)
  }
  put(real_plan)
  cat(sprintf("DRAW %s %-5s sd %s | over-seed sd of sd %s | mean %s | wall/predict %.2f\n",
              rt, pl, paste(sprintf("%.3f", colMeans(sds)), collapse = " "),
              paste(sprintf("%.3f", apply(sds, 2, sd)), collapse = " "),
              paste(sprintf("%.3f", colMeans(mus)), collapse = " "), el / S))
}
for (nd_ in c(1000L, 4000L, 16000L)) for (pl in c("own", "first")) {
  if (pl == "first") put(function(fit, gov) NULL)
  set.seed(1)
  t0 <- proc.time()[[3]]
  p <- q(predict(fits$reml, newdata = nd, summary = FALSE, ndraws = nd_))
  el <- proc.time()[[3]] - t0
  put(real_plan)
  cat(sprintf("COST reml %s ndraws %d wall %.2f\n", pl, nd_, el))
}
cat("DONE\n")
