# Lane gpjoint, item 3: summary of dev/gpjoint-cost2.R logs. Per class and
# n: wall of the build (copy), of 0.87.1's ladder (nodrop) and of no
# profile start (off), the ratios over off, the profile's own wall, the
# rows each ladder moved up from off by more than 1e-3, and every row where
# copy and nodrop end apart by more than 1e-6 or warn differently.
#   Rscript dev/gpjoint-cost2sum.R <log> [<log> ...]
L <- unlist(lapply(commandArgs(TRUE), readLines))
L <- grep("^COST2 ", L, value = TRUE)
num <- function(s) as.numeric(regmatches(s, gregexpr("-?[0-9]+[.][0-9]+", s))[[1]])
rows <- lapply(L, function(l) {
  p <- strsplit(l, " [|] ")[[1]]
  id <- strsplit(sub("^COST2 ", "", p[1]), " ")[[1]]
  ll <- num(p[2])
  wl <- num(p[3])
  pr <- num(p[4])
  w <- regmatches(p[5], gregexpr("\\[[^]]*\\]", p[5]))[[1]]
  list(cl = id[1], cn = id[2], n = id[3], seed = id[4], ll = ll, wl = wl,
       pr = pr, w = w)
})
tot <- list()
for (key in unique(vapply(rows, function(r) paste(r$cl, r$n), ""))) {
  rr <- Filter(function(r) paste(r$cl, r$n) == key, rows)
  W <- Reduce(`+`, lapply(rr, `[[`, "wl"))
  P <- Reduce(`+`, lapply(rr, `[[`, "pr"))
  mc <- sum(vapply(rr, function(r) r$ll[1] > r$ll[3] + 1e-3, NA))
  mn <- sum(vapply(rr, function(r) r$ll[2] > r$ll[3] + 1e-3, NA))
  cat(sprintf(paste("COST2SUM %s rows %d | wall copy %.2f nodrop %.2f off %.2f",
                    "| ratio copy %.3f nodrop %.3f | prof copy %.2f nodrop %.2f",
                    "(%.3f) | moved up copy %d nodrop %d\n"),
              key, length(rr), W[1], W[2], W[3], W[1] / W[3], W[2] / W[3],
              P[1], P[2], P[1] / P[2], mc, mn))
}
for (cl in unique(vapply(rows, `[[`, "", "cl"))) {
  rr <- Filter(function(r) r$cl == cl, rows)
  W <- Reduce(`+`, lapply(rr, `[[`, "wl"))
  cat(sprintf("COST2CLASS %s rows %d | ratio copy %.3f nodrop %.3f\n", cl,
              length(rr), W[1] / W[3], W[2] / W[3]))
}
nd <- 0L
for (r in rows) {
  if (abs(r$ll[1] - r$ll[2]) > 1e-6 || r$w[1] != r$w[2]) {
    nd <- nd + 1L
    cat(sprintf("APART %s %s %s %s | copy %.6f %s nodrop %.6f %s off %.6f\n",
                r$cl, r$cn, r$n, r$seed, r$ll[1], r$w[1], r$ll[2], r$w[2],
                r$ll[3]))
  }
  if (r$ll[2] > r$ll[3] + 1e-3) {
    cat(sprintf("MOVED %s %s %s %s | copy %.6f nodrop %.6f off %.6f\n",
                r$cl, r$cn, r$n, r$seed, r$ll[1], r$ll[2], r$ll[3]))
  }
}
cat(sprintf("COST2 rows %d | copy and nodrop apart on %d\n", length(rows), nd))
