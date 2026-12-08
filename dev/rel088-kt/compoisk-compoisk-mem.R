# Lane compoisk, fix round: time and peak memory of one broad row, at
# orders 1 and 4 (a Laplace fit asks for 4), on the lane build. The
# terms are taken 2^16 at a time, so memory should not grow with the
# spread. mu 1e4 and nu 1e-5, 3e-6, 1e-6, 1e-7 (about 6e5 to 2e7
# terms; the last is past the 2^24 cap).
#   Rscript dev/compoisk-mem.R > dev/compoisk-out/mem.txt
source("C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-kt/compoisk-compoisk-libs.R")
compoisk_header()
ns <- asNamespace("frmtmb")
for (nu in c(1e-5, 3e-6, 1e-6, 1e-7)) {
  for (o in c(1L, 4L)) {
    invisible(gc(reset = TRUE))
    t0 <- proc.time()[["elapsed"]]
    r <- ns$cmp_row(nu * log(1e4), nu, 3, 3, 0, o)
    t1 <- proc.time()[["elapsed"]] - t0
    g <- gc()
    cat(sprintf("mu 1e4 nu %g order %d: %.1f s, peak %.0f MB (Vcells max used), value %.6f, limit %s\n",
                nu, o, t1, g[2, 6], r$val, r$limit))
  }
}
