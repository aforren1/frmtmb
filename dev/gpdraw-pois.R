# Lane gpdraw: predict() on a poisson exact gp() field beside (1 | g), where
# the field's mode takes several Newton steps, under ML, REML and profile.
# No exact reference (the field's law given the parameters is not normal);
# the routes are compared with each other: profile has the ML estimates.
# Also the time of predict(), the cost of the Newton route at m positions.
# Data: set.seed(5480), m distinct x in (0, 10), 10 groups with effects
# N(0, 0.4), y ~ Poisson(exp(1 + sin(x) + u)). predict() at rows 10 and
# m / 2 (their own g), ndraws 1000, set.seed(1); time = elapsed, best of 2.
# Args: arm (base|lane) m [ndraws, default 1000]
args <- commandArgs(TRUE)
arm <- args[1]
m <- as.integer(args[2])
nd_draws <- if (length(args) > 2) as.integer(args[3]) else 1000L
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gpdraw-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "brms",
    as.character(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1])
    invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage"))
  attr(v, "w") <- w
  v
}
set.seed(5480)
d <- data.frame(x = sort(stats::runif(m, 0, 10)))
d$g <- factor(sample(rep(1:10, length.out = m)))
u <- stats::rnorm(10, 0, 0.4)
d$y <- stats::rpois(m, exp(1 + sin(d$x) + u[d$g]))
rows <- c(10L, m %/% 2L)
nd <- d[rows, c("x", "g")]
routes <- list(ml = list(), reml = list(REML = TRUE),
               profile = list(control = frmtmb_control(profile = TRUE)))
for (rt in names(routes)) {
  a <- c(list(bf(y ~ gp(x) + (1 | g)), data = d, family = poisson()),
         routes[[rt]])
  t0 <- proc.time()[[3]]
  fit <- tryCatch(quiet(do.call(frm, a)), error = function(e) e)
  tf <- proc.time()[[3]] - t0
  if (inherits(fit, "error")) {
    cat("FIT", m, rt, "ERROR", conditionMessage(fit), "\n")
    next
  }
  cat(sprintf("FIT %d %s ll %.6f theta %s %.1fs w [%s]\n", m, rt,
              as.numeric(logLik(fit)),
              paste(sprintf("%.4f", fit$estimates$theta), collapse = ","),
              tf, paste(attr(fit, "w"), collapse = ",")))
  plan <- ns$gp_field_draw_plan(fit, ns$gp_drawn_b(fit))
  cat("PLAN", m, rt, "NULL", is.null(plan), "newton NULL",
      is.null(plan$newton), "\n")
  tp <- Inf
  for (k in 1:2) {
    set.seed(1)
    t0 <- proc.time()[[3]]
    p <- quiet(predict(fit, newdata = nd, summary = FALSE, ndraws = nd_draws))
    tp <- min(tp, proc.time()[[3]] - t0)
  }
  set.seed(1)
  f <- quiet(fitted(fit, newdata = nd))
  cat(sprintf("POIS %s %d %s | sd %s | mean %s fitted %s | %.2fs w [%s]\n",
              arm, m, rt,
              paste(sprintf("%.3f", apply(p, 2, stats::sd)), collapse = " "),
              paste(sprintf("%.3f", colMeans(p)), collapse = " "),
              paste(sprintf("%.3f", f[, 1]), collapse = " "),
              tp, paste(unique(attr(p, "w")), collapse = ",")))
}
cat("DONE\n")
