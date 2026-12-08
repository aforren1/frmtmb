# Review of lane gpdraw: routes the lane did not measure. Each fit with an
# exact gp() and each predict() variant, on both arms: error or not, the
# shape, warnings, and the draw sd at two rows. set.seed(1) before each call.
# Args: arm
args <- commandArgs(TRUE)
arm <- args[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gpdraw-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
wq <- function(expr) {
  w <- character(0)
  v <- tryCatch(withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, substr(conditionMessage(c), 1, 70))
    invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage")),
  error = function(e) structure(conditionMessage(e), class = "err"))
  attr(v, "w") <- unique(w)
  v
}
set.seed(9300)
n <- 40
d <- data.frame(x = sort(stats::runif(n, 0, 10)), z = stats::rnorm(n))
d$g <- factor(rep(1:5, length.out = n))
d$g2 <- factor(rep(1:4, each = 10))
d$h <- factor(rep(c("a", "b"), length.out = n))
u <- stats::rnorm(5, 0, 0.5)
d$y <- 2 * sin(d$x) + u[d$g] + stats::rnorm(n, 0, 0.3 * exp(0.3 * d$z))
d$y2 <- cos(d$x) + stats::rnorm(n, 0, 0.3)
d$cnt <- stats::rpois(n, exp(1 + sin(d$x) + u[d$g]))
nd <- d[c(5L, 20L), ]
ndnew <- nd
ndnew$g <- factor(c("9", "9"), levels = c(levels(d$g), "9"))
fits <- list(
  sig_re = list(bf(y ~ gp(x) + (1 | g), sigma ~ (1 | g2)), gaussian()),
  gp_sigma = list(bf(y ~ x + (1 | g), sigma ~ gp(z)), gaussian()),
  gp_hsgp = list(bf(y ~ gp(x) + gp(z, k = 8) + (1 | g)), gaussian()),
  gp_slope = list(bf(y ~ gp(x) + (1 + z | g)), gaussian()),
  two_re = list(bf(y ~ gp(x) + (1 | g) + (1 | g2)), gaussian()),
  gp_reml = list(bf(y ~ gp(x) + (1 | g)), gaussian(), TRUE),
  pois = list(bf(cnt ~ gp(x) + (1 | g)), poisson()),
  nl = list(bf(y ~ a + b * x, a ~ gp(x), b ~ 1, nl = TRUE), gaussian()),
  mv = list(bf(y ~ gp(x) + (1 | g)) + bf(y2 ~ x) + set_rescor(FALSE),
            gaussian()),
  gp_by_num = list(bf(y ~ gp(x, by = z) + (1 | g)), gaussian()),
  gp_2d = list(bf(y ~ gp(x, z) + (1 | g)), gaussian())
)
calls <- list(
  def = function(f) predict(f, newdata = nd, summary = FALSE, ndraws = 400),
  summ = function(f) predict(f, newdata = nd, ndraws = 400),
  insample1 = function(f) predict(f, summary = FALSE, ndraws = 1),
  nd2 = function(f) predict(f, newdata = nd, summary = FALSE, ndraws = 2),
  reNA = function(f) predict(f, newdata = nd, re_formula = NA,
                             summary = FALSE, ndraws = 400),
  reg = function(f) predict(f, newdata = nd, re_formula = ~ (1 | g),
                            summary = FALSE, ndraws = 400),
  newlv_unc = function(f) predict(f, newdata = ndnew, allow_new_levels = TRUE,
                                  sample_new_levels = "uncertainty",
                                  summary = FALSE, ndraws = 400),
  newlv_old = function(f) predict(f, newdata = ndnew, allow_new_levels = TRUE,
                                  sample_new_levels = "old_levels",
                                  summary = FALSE, ndraws = 400),
  far = function(f) {
    n2 <- nd
    n2$x <- c(12, 15)
    predict(f, newdata = n2, summary = FALSE, ndraws = 400)
  },
  epred = function(f) posterior_epred(f, newdata = nd, ndraws = 400),
  ppd = function(f) posterior_predict(f, newdata = nd, ndraws = 400)
)
for (nm in names(fits)) {
  fx <- fits[[nm]]
  t0 <- proc.time()[[3]]
  fit <- wq(frm(fx[[1]], data = d, family = fx[[2]],
                REML = isTRUE(fx[3][[1]])))
  if (inherits(fit, "err")) {
    cat(sprintf("FIT %s ERROR %s\n", nm, fit))
    next
  }
  nt <- tryCatch(ns$gp_field_newton_plan(fit), error = function(e) "ERR")
  cat(sprintf("FIT %s %.1fs newton plan %s w [%s]\n", nm,
              proc.time()[[3]] - t0,
              if (is.null(nt)) "NULL" else if (identical(nt, "ERR")) "ERR"
              else "yes", paste(attr(fit, "w"), collapse = " | ")))
  for (cl in names(calls)) {
    set.seed(1)
    t0 <- proc.time()[[3]]
    p <- wq(calls[[cl]](fit))
    tt <- proc.time()[[3]] - t0
    if (inherits(p, "err")) {
      cat(sprintf("  CALL %s %s %s ERROR %s\n", arm, nm, cl,
                  substr(p, 1, 160)))
      next
    }
    a <- if (is.list(p) && !is.data.frame(p)) p[[1]] else p
    a <- as.matrix(if (is.array(a) && length(dim(a)) == 3) a[, , 1] else a)
    sds <- if (cl %in% c("summ")) a[, 2] else apply(a, 2, stats::sd)
    cat(sprintf("  CALL %s %s %s dim %s | sd/EstErr %s | %.1fs w [%s]\n",
                arm, nm, cl, paste(dim(a), collapse = "x"),
                paste(sprintf("%.3f", sds[seq_len(min(2, length(sds)))]),
                      collapse = " "), tt,
                paste(attr(p, "w"), collapse = " | ")))
  }
}
cat("DONE\n")
