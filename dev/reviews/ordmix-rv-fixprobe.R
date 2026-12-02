# Review of lane ordmix, backlog 5653: a candidate repair, measured in a
# session only (no file of the lane is edited). On the lane build, the
# restart gate and the two newton_polish() thresholds are made to count
# per unit of mean weight only where that is stricter (min(1, fs)), so
# that weights above 1 keep 0.84.0's absolute rules. Then: the flipped
# cases of dev/reviews/ordmix-rv-gate.R, and the case of the lane's test
# "constant weights do not move the optimizer's stop" (weights 1, 1/1000,
# 10).
#   Rscript dev/reviews/ordmix-rv-fixprobe.R
.libPaths(c("C:/Users/adf44/source/r/wt-ordmix-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
patch <- function(name, from, to) {
  f <- get(name, ns)
  txt <- deparse(f, width.cutoff = 500L, control = "all")
  hit <- grepl(from, txt, fixed = TRUE)
  if (sum(hit) != 1L) {
    cat("lines with fs in", name, ":\n")
    cat(grep("fs", txt, value = TRUE, fixed = TRUE), sep = "\n")
    stop("patch target not unique: ", from)
  }
  txt[hit] <- sub(from, to, txt[hit], fixed = TRUE)
  g <- eval(parse(text = txt))
  environment(g) <- ns
  unlockBinding(name, ns)
  assign(name, g, envir = ns)
  lockBinding(name, ns)
}
patch("optimize_obj", "(cs$units %||% 1)))/fs",
      "(cs$units %||% 1)))/min(1, fs)")
patch("newton_polish", "fs * (control$grad_tol",
      "min(1, fs) * (control$grad_tol")
patch("newton_polish", "* fs)", "* min(1, fs))")
src <- readLines("dev/reviews/ordmix-rv-w.R")
eval(parse(text = src[grep("^mkd <- ", src):(grep("^pr_b <- ", src) - 1L)]))
eval(parse(text = src[grep("^pat <- ", src):(grep("^res <- list", src) - 1L)]))
probe <- list(
  list("bin_re", "cont", 1, bf(yb | weights(w) ~ x + (1 | g)), bernoulli()),
  list("pois_re", "freq", 1, bf(yp | weights(w) ~ x + (1 | g)), poisson()),
  list("cum_re", "cont", 2, bf(yo | weights(w) ~ x + (1 | g)), cumulative()),
  list("reml", "freq", 1, bf(yg | weights(w) ~ x + (1 | g)), gaussian())
)
for (p in probe) {
  d <- mkd(p[[3]])
  d$w <- pat(d, p[[2]], p[[3]]) * 1e4
  w <- character()
  f <- withCallingHandlers(
    frm(p[[4]], family = p[[5]], data = d, REML = p[[1]] == "reml"),
    warning = function(c) {
      w <<- c(w, class(c)[1])
      invokeRestart("muffleWarning")
    }, message = function(c) invokeRestart("muffleMessage"))
  cat(sprintf("patched %-7s %-5s seed %d | ll %.6f code %d evals %d gmax %.3g | %s\n",
              p[[1]], p[[2]], p[[3]], as.numeric(logLik(f)),
              f$opt$convergence, f$opt$evals, max(abs(f$obj$gr(f$opt$par))),
              if (length(w)) paste(w, collapse = ",") else "-"))
}
set.seed(2)
d <- data.frame(x = rnorm(1000), z = rnorm(1000))
cls <- stats::rbinom(1000, 1, 0.4)
lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + stats::rlogis(1000)
d$y <- 1L + (lat > -1 + 0.1 * d$z) + (lat > 0) + (lat > 1 - 0.1 * d$z)
ll <- vapply(c(1, 1 / 1000, 10), function(w) {
  d$w <- w
  as.numeric(logLik(suppressWarnings(suppressMessages(
    frm(bf(y | weights(w) ~ x + z), family = mixture(cumulative(), sratio()),
        data = d))))) / w
}, 0)
cat(sprintf("patched cum_sratio seed 2 | per-unit ll w 1 %.6f, 1/1000 %.6f, 10 %.6f\n",
            ll[1], ll[2], ll[3]))
cat("ORDMIX-RV fixprobe done", format(Sys.time()), "\n")
