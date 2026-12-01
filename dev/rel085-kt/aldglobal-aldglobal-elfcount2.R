# rel085 key-table copy (lane aldglobal) of dev/aldglobal-elfcount2.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - readLines(): dev/aldglobal-elfcount.R -> dev/rel085-kt/aldglobal-aldglobal-elfcount.R
# ----- original script follows -----
# Lane aldglobal, item 5381, second count: dev/aldglobal-elfcount.R with a
# second reference profile at offsets the fit-end check does not read
# (-1.25, -0.75, -0.25, 0.25, 0.75, 1.25), so that a count against it is
# not the check's own construction. "short" is a point of either profile
# above the fit by more than 1e-3; "short2" one of the second profile.
#   Rscript dev/aldglobal-elfcount2.R <base|lane> <smoothing values>
a <- commandArgs(TRUE)
src <- readLines("dev/rel085-kt/aldglobal-aldglobal-elfcount.R")
# reuse the first script's setup and functions, up to its loop
cut <- grep("^offsets <- ", src)
eval(parse(text = src[seq_len(cut - 1L)]))
offsets <- c(-3, -2, -1, -0.5, 0.5, 1, 2, 4, 8)
off2 <- c(-1.25, -0.75, -0.25, 0.25, 0.75, 1.25)
combos <- list(c("g4", 0.5), c("g10", 0.5), c("g2", 0.5), c("al4", 0.5),
               c("g4", 0.9))
res <- NULL
for (h in hs) for (cb in combos) for (s in 1:10) {
  d <- mk_data(20261113 + s, cb[1])
  fo <- bf(y ~ x + (1 | g), quantile = as.numeric(cb[2]))
  t0 <- proc.time()[["elapsed"]]
  r <- cap(frm(fo, family = quantile_elf(smoothing = h), data = d))
  tf <- proc.time()[["elapsed"]] - t0
  f <- r$v
  if (inherits(f, "error")) next
  ll <- as.numeric(logLik(f))
  g1 <- max(profile_sd(f, offsets)) - ll
  g2 <- max(profile_sd(f, off2)) - ll
  cls <- unique(sub("^frmtmb_", "", r$wc))
  cat(sprintf(paste0("h %.2f %-3s q %s seed %2d code %d ll %.4f gap10 %+.4f ",
                     "gap6 %+.4f time %.2f | %s\n"),
              h, cb[1], cb[2], s, f$opt$convergence, ll, g1, g2, tf,
              paste(cls, collapse = ",")))
  res <- rbind(res, data.frame(h = h, g1 = g1, g2 = g2,
                               code = f$opt$convergence,
                               warned = length(cls) > 0,
                               saw = "laplace_sawtooth" %in% cls, time = tf))
}
for (k in split(res, res$h)) {
  sh <- pmax(k$g1, k$g2) > 1e-3
  sh2 <- k$g2 > 1e-3
  cat(sprintf(paste0("SUMMARY h %.2f: n %d | short (either profile) %d, ",
                     "silent %d | short (6-point only) %d, silent %d | ",
                     "sawtooth warned %d (not short by either: %d) | median ",
                     "time %.2f max %.2f\n"),
              k$h[1], nrow(k), sum(sh), sum(sh & k$code == 0 & !k$warned),
              sum(sh2), sum(sh2 & k$code == 0 & !k$warned), sum(k$saw),
              sum(k$saw & !sh), median(k$time), max(k$time)))
}
cat("DONE\n")
