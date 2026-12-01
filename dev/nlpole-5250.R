# Lane nlpole: item 5250. The 0.83.0 starts past a band keep the body's
# other coefficients at the fit. On the fresh rows where those starts ran
# (bernoulli and binomial mm, seeds 11, 33, 44, 55; dev/nlstop-fresh.R
# generator), compare the default fit with fits from each side of the
# band (K half the band's width past its ends), Vm at the fit and at 0
# (the default start), nl_starts = FALSE.
#   NLPOLE_ARM=before|after Rscript dev/nlpole-5250.R
source("dev/nlpole-common.R")
src <- parse("dev/nlstop-fresh.R")
keep <- vapply(src, function(e) {
  is.call(e) && identical(e[[1L]], as.name("<-")) &&
    as.character(e[[2L]])[1] %in% c("F", "pos", "B", "gen", "form")
}, NA)
for (e in src[keep]) eval(e, globalenv())
for (fam in c("bernoulli", "binomial")) for (seed in c(11, 33, 44, 55)) {
  d <- gen(fam, "mm", seed * 1000 + match("mm", names(B)))
  fm <- form(fam, "mm")
  r <- tt(frm(fm, family = F[[fam]], data = d))
  vm <- if (iserr(r)) NA else r$estimates$beta[1]
  lo <- -max(d$xp); hi <- -min(d$xp); half <- (hi - lo) / 2
  res <- character(0)
  best <- -Inf
  for (K0 in c(lo - half, hi + half)) for (V0 in c(vm, 0)) {
    if (is.na(V0)) next
    q <- tt(frm(fm, family = F[[fam]], data = d,
                start = list(beta = c(V0, K0)),
                control = frmtmb_control(nl_starts = FALSE)))
    res <- c(res, sprintf("K0 %.2f Vm0 %.3g -> %.6f", K0, V0, llv(q)))
    best <- max(best, llv(q), na.rm = TRUE)
  }
  cat(sprintf("PAST %s mm %d | default %.6f Vm %.4g K %.4g warn %s msg %s | best %.6f short %.3f\n",
              fam, seed, llv(r), vm, if (iserr(r)) NA else r$estimates$beta[2],
              wsum(r), msum(r), best, best - llv(r)))
  cat("   ", paste(res, collapse = " | "), "\n")
}
cat("DONE\n")
