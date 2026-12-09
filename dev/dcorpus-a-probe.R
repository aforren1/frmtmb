# Scratch (lane dcorpus, helper a): runs a case's independent route and a
# profile over one key on the fit's own objective.
#   bash dev/fitcorpus/rscript.sh dev/dcorpus-a-probe.R <id> <key> <v1,v2,..>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases(a[1])[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
d <- cs$data(cs$seed)
if (is.function(cs$ref$indep)) {
  r <- tryCatch(cs$ref$indep(d), error = function(e) e)
  if (inherits(r, "error")) cat("indep ERROR", conditionMessage(r), "\n") else
    { cat("indep nll", format(r$nll, digits = 12), r$how, "\n"); print(r$se) }
}
if (length(a) >= 3) {
  fit <- suppressWarnings(suppressMessages(cs$fit(d)))
  obj <- fit$obj
  keys <- fc_outer_keys(fit)
  p0 <- fit$opt$par
  j <- which(keys == a[2])
  vals <- as.numeric(strsplit(a[3], ",")[[1]])
  fr <- setdiff(seq_along(p0), j)
  set.seed(1)
  for (v in vals) {
    best <- Inf; bp <- NULL
    for (s in 1:8) {
      q0 <- p0
      if (s > 1) q0[fr] <- p0[fr] + rnorm(length(fr), 0, 1)
      pf <- function(z) { q <- q0; q[fr] <- z; q[j] <- v
        f <- tryCatch(obj$fn(q), error = function(e) NaN)
        if (!is.finite(f)) 1e10 else f }
      o <- suppressWarnings(nlminb(q0[fr], pf))
      if (o$objective < best) { best <- o$objective; bp <- o$par }
    }
    cat(sprintf("%s %10g  fn %.7f  others %s\n", a[2], v, best,
                paste(format(bp, digits = 5), collapse = " ")))
  }
}
