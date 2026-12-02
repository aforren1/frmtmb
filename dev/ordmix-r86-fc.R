# Lane ordmix (round of 2026-11-30), backlog 5604: why (1 + x | g) in an
# ordinal mixture stops at "false convergence". Data of dev/ordstarts-run.R
# (dev/ordmix-r86-defer.R's mkg()), cum_cum, slope design. Per seed: the
# default fit's code, message and the outer parameters; the AD gradient
# at the stop against central differences of the objective (step 1e-5 in
# each coordinate); the inner gradient at the modes; and the smallest
# eigenvalue of the inner Hessian. Then the same data with (1 + x || g).
#   Rscript dev/ordmix-r86-fc.R <arm> <n> <G> <seeds> <out.txt>
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
nobs <- as.integer(args[2])
G <- as.integer(args[3])
seeds <- eval(parse(text = args[4]))
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
sink(args[5], split = TRUE)
cat("lib:", find.package("frmtmb"), "\n")
famname <- "cum_cum"
re <- "slope"
src <- readLines("dev/optima-csmix.R")
eval(parse(text = src[grep("^mk <- ", src):(grep("^one <- ", src) - 1L)]))
src <- readLines("dev/ordmix-r86-defer.R")
eval(parse(text = src[grep("^mkg <- ", src):(grep("^clean <- ", src) - 1L)]))
q <- function(e) suppressWarnings(suppressMessages(e))
for (s in seeds) {
  d <- mkg(s)
  f <- q(frm(bf(y ~ x + z + (1 + x | g)),
             family = mixture(cumulative(), cumulative()), data = d))
  p <- f$opt$par
  obj <- f$obj
  g <- obj$gr(p)
  fd <- vapply(seq_along(p), function(i) {
    h <- 1e-5
    u <- p
    l <- p
    u[i] <- u[i] + h
    l[i] <- l[i] - h
    (obj$fn(u) - obj$fn(l)) / (2 * h)
  }, 0)
  obj$fn(p)
  e <- obj$env
  lp <- e$last.par
  jg <- as.numeric(e$f(lp, order = 1))
  H <- e$spHess(lp, random = TRUE)
  ev <- range(eigen(as.matrix(H), symmetric = TRUE, only.values = TRUE)$values)
  nm <- paste0(names(p), ave(seq_along(p), names(p), FUN = seq_along))
  cat(sprintf("\n=== seed %d: ll %.4f code %d (%s)\n", s,
              as.numeric(logLik(f)), f$opt$convergence, f$opt$message))
  print(data.frame(par = nm, est = signif(p, 5), ad_grad = signif(g, 4),
                   fd_grad = signif(fd, 4)), row.names = FALSE)
  cat("inner gradient at the modes, max |.|:",
      signif(max(abs(jg[e$random])), 4), "; inner Hessian eigenvalues",
      paste(signif(ev, 4), collapse = " to "), "\n")
  fu <- q(frm(bf(y ~ x + z + (1 + x || g)),
              family = mixture(cumulative(), cumulative()), data = d))
  cat(sprintf("(1 + x || g): ll %.4f code %d (%s), max |grad| %.3g\n",
              as.numeric(logLik(fu)), fu$opt$convergence, fu$opt$message,
              max(abs(fu$obj$gr(fu$opt$par)))))
}
cat("DONE\n")
sink()
