# Lane slopecenter: summarize dev/slopecenter-oos.R output. Short = more
# than 1e-3 below the best arm of every library given (ref, F, T, D).
# Per design and library: D engaged, D short (silent, max), T short
# (silent, max), D warned at the maximum (false warning), ref short.
# Usage: Rscript dev/slopecenter-oos-sum.R <before.tsv> [after.tsv]
a <- commandArgs(TRUE)
rd <- function(f) utils::read.delim(f, quote = "", comment.char = "",
                                    stringsAsFactors = FALSE)
L <- lapply(a, rd)
names(L) <- c("before", "after")[seq_along(L)]
key <- paste(L[[1]]$design, L[[1]]$seed)
for (x in L) stopifnot(identical(paste(x$design, x$seed), key))
best <- do.call(pmax, c(lapply(L, function(x) {
  pmax(x$ll_ref, x$ll_F, x$ll_T, x$ll_D, na.rm = TRUE)
}), na.rm = TRUE))
k <- 1e-3
sh <- function(ll, i = seq_along(best)) ifelse(is.na(ll), TRUE, best[i] - ll > k)
mx <- function(v) if (any(is.finite(v))) signif(max(v, na.rm = TRUE), 3) else NA
options(width = 250)
for (nm in names(L)) {
  x <- L[[nm]]
  dD <- best - x$ll_D
  dT <- best - x$ll_T
  dF <- best - x$ll_F
  out <- do.call(rbind, lapply(split(seq_len(nrow(x)),
                                     factor(x$design, unique(x$design))),
    function(i) {
      data.frame(design = x$design[i[1]], n = length(i),
        eng = sum(x$as_D[i], na.rm = TRUE),
        shF = sum(sh(x$ll_F[i], i)),
        shD = sum(sh(x$ll_D[i], i)),
        silD = sum(sh(x$ll_D[i], i) & x$w_D[i] == 0, na.rm = TRUE),
        maxD = mx(dD[i]),
        shT = sum(sh(x$ll_T[i], i)),
        silT = sum(sh(x$ll_T[i], i) & x$w_T[i] == 0, na.rm = TRUE),
        maxT = mx(dT[i]),
        falseD = sum(!sh(x$ll_D[i], i) & x$w_D[i] > 0, na.rm = TRUE),
        falseT = sum(!sh(x$ll_T[i], i) & x$w_T[i] > 0, na.rm = TRUE),
        shRef = sum(!is.na(x$ll_ref[i]) & sh(x$ll_ref[i], i)),
        naD = sum(is.na(x$ll_D[i])),
        tD_tF = signif(stats::median(x$t_D[i] / pmax(x$t_F[i], 0.01)), 3),
        tD_tF90 = signif(stats::quantile(x$t_D[i] / pmax(x$t_F[i], 0.01),
                                         0.9), 3))
    }))
  cat("=====", nm, "(", a[match(nm, names(L))], ")\n")
  print(out, row.names = FALSE)
  cat(sprintf(paste0("TOTAL %s n %d ; D short %d (silent %d, max %.3g) ;",
                     " T short %d (silent %d, max %.3g) ; F short %d ;",
                     " D false warn %d ; T false warn %d\n"),
              nm, nrow(x), sum(sh(x$ll_D)),
              sum(sh(x$ll_D) & x$w_D == 0, na.rm = TRUE), max(dD, na.rm = TRUE),
              sum(sh(x$ll_T)), sum(sh(x$ll_T) & x$w_T == 0, na.rm = TRUE),
              max(dT, na.rm = TRUE), sum(sh(x$ll_F)),
              sum(!sh(x$ll_D) & x$w_D > 0, na.rm = TRUE),
              sum(!sh(x$ll_T) & x$w_T > 0, na.rm = TRUE)))
  i <- which(sh(x$ll_D) | (!sh(x$ll_D) & x$w_D > 0))
  if (length(i)) {
    cat("D short or warned:\n")
    print(data.frame(design = x$design[i], seed = x$seed[i],
                     short = signif(dD[i], 3), wD = x$w_D[i],
                     wt = substr(x$wt_D[i], 1, 150)), row.names = FALSE)
  }
}
