# Lane ordmix, backlog 5611, the absent case: a degenerate ending whose
# other component keeps every standard error. test-ordinal-mixture.R's
# "a component run off to a degenerate boundary warns" (cum_cum, seed 19,
# n = 300, starts = 0) and the cauchit step function of "strong
# predictors are not a degenerate boundary" (seed 4): every warning at
# the fit, with its classes, and the lost standard errors per component.
#   Rscript dev/ordmix-r86-absent5611.R <arm> <out.txt>
args <- commandArgs(trailingOnly = TRUE)
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (args[1] == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
sink(args[2], split = TRUE)
cat("lib:", find.package("frmtmb"), "\n")
gen <- function(seed) {
  set.seed(seed)
  x <- rnorm(300)
  cls <- rbinom(300, 1, 0.4)
  lat <- ifelse(cls == 1, 1.5 * x + 1, -0.8 * x - 1) + rlogis(300)
  data.frame(x = x, y = 1L + (lat > -1.5) + (lat > 0) + (lat > 1.5))
}
margin <- function(seed, n = 500) {
  set.seed(seed)
  x <- rnorm(n)
  cls <- rbinom(n, 1, 0.4)
  lat <- ifelse(cls == 1, 1.5 * x + 1, -0.8 * x - 1) + rcauchy(n)
  cut_at <- c(-1.5, 0, 1.5)
  data.frame(x = x, y = 1L + (lat > cut_at[1]) + (lat > cut_at[2]) +
               (lat > cut_at[3]))
}
grab <- function(expr) {
  w <- character()
  cl <- character()
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    cl <<- c(cl, class(x)[1])
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w, cl = cl)
}
cases <- list(
  cum_cum_19 = quote(frm(bf(y ~ x), family = mixture(cumulative(),
                                                     cumulative()),
                         data = gen(19),
                         control = frmtmb_control(starts = 0))),
  cauchit_4 = quote(frm(bf(y ~ x), family = mixture(cumulative("cauchit"),
                                                    cumulative("cauchit")),
                        data = margin(4),
                        control = frmtmb_control(starts = 0))))
for (nm in names(cases)) {
  r <- grab(eval(cases[[nm]]))
  se <- frmtmb:::mixture_ord_thres_se(r$v, "y")
  cat(sprintf("\n== %s: ll %.4f code %d; thres SE %s; lost %s\n", nm,
              as.numeric(logLik(r$v)), r$v$opt$convergence,
              paste(signif(se, 3), collapse = ", "),
              paste(attr(se, "lost"), collapse = ", ")))
  for (i in seq_along(r$w)) cat(" [", r$cl[i], "]", substr(r$w[i], 1, 300),
                                "\n")
}
cat("DONE\n")
sink()
