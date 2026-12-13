# Lane nestq: candidate designs for the core test over 20 ulp draws
# (y * (1 + 2e-15 k), k = 0..19). Per draw: time, alpha, the reported
# objective minus the nested rule anchored at the estimate (gap), rounds,
# warning classes and the first words of each.
# Run: NESTQ_LIB=<lib or empty> Rscript dev/nestq-ulpcand.R
nestq_lib <- Sys.getenv("NESTQ_LIB")
.libPaths(c(if (nzchar(nestq_lib)) nestq_lib,
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
src <- readLines("dev/nestq-design.R")
eval(parse(text = src[grep("^ns <- ", src):(grep("^designs <- ", src) - 1)]))
cands <- list(A = c(ng = 6, nt = 4, sa = 0.7, sb = 0.6, al = 3, seed = 2),
              B = c(ng = 8, nt = 6, sa = 0.7, sb = 0.6, al = 2, seed = 2),
              C = c(ng = 6, nt = 4, sa = 0.7, sb = 0.6, al = 5, seed = 3))
pick <- strsplit(Sys.getenv("NESTQ_CANDS", "A,B,C"), ",")[[1]]
for (nm in pick) {
  ds <- cands[[nm]]
  d0 <- sim(ds[["seed"]], ds[["ng"]], ds[["nt"]], ds[["sa"]], ds[["sb"]], ds[["al"]])
  gaps <- numeric(0); tt <- numeric(0)
  for (k in 0:19) {
    d <- d0; d$y <- d0$y * (1 + 2e-15 * k)
    w <- character(0)
    t0 <- proc.time()[[3]]
    fit <- suppressMessages(withCallingHandlers(
      frm(fo, data = d, family = skew_normal(), quadrature = TRUE,
          start = start0(d)),
      warning = function(c) {
        w <<- c(w, paste0(class(c)[1], ":", substr(conditionMessage(c), 1, 50)))
        invokeRestart("muffleWarning")
      }))
    el <- proc.time()[[3]] - t0
    p <- fit$opt$par
    gap <- fit$opt$objective - rule_at(fit, p)
    gaps <- c(gaps, gap); tt <- c(tt, el)
    cat(sprintf("%s k=%2d %5.1fs rounds=%s alpha=%-10.4g obj=%.6f gap=%+.3g | %s\n",
                nm, k, el, fit$quad_nested$rounds, p[[4]], fit$opt$objective, gap,
                paste(w, collapse = " | ")))
  }
  cat(sprintf("%s: |gap| > 1e-6 on %d of 20; seconds total %.1f max %.1f\n",
              nm, sum(abs(gaps) > 1e-6), sum(tt), max(tt)))
}
cat("done\n")
