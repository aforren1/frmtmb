# Lane startchk: the cost base. Reads the two rounds of
# dev/startchk-timing-base.R (rellib-r31, and the lane's build with the
# check off; each round's pair ran side by side) and the a/b/c timing, and
# prints this build with the check off against rellib-r31, and the shipped
# build (slot b) against rellib-r31. No fit.
#   bash dev/fitcorpus/rscript.sh dev/startchk-tbase.R [tbase-dir] [timing-dir]
a <- commandArgs(TRUE)
td <- if (length(a) >= 1) a[1] else "dev/startchk-out/tbase"
tm <- if (length(a) >= 2) a[2] else "dev/startchk-out/timing"
source("dev/startchk-corpus/lib.R")
rd <- function(f) {
  x <- fc_read_tsv(f)
  x$sec <- as.numeric(x$sec)
  x
}
r31 <- merge(rd(file.path(td, "r31-1.tsv")), rd(file.path(td, "r31-2.tsv")),
             by = c("id", "kind"))
off <- merge(rd(file.path(td, "off-1.tsv")), rd(file.path(td, "off-2.tsv")),
             by = c("id", "kind"))
r31$base <- pmin(r31$sec.x, r31$sec.y)
off$off <- pmin(off$sec.x, off$sec.y)
m <- merge(r31[c("id", "kind", "base", "sec.x", "sec.y")],
           off[c("id", "off", "sec.x", "sec.y")], by = "id",
           suffixes = c(".r31", ".off"))
T <- do.call(rbind, lapply(list.files(tm, "[.]tsv$", full.names = TRUE),
                           fc_read_tsv))
for (v in c("a", "b", "c")) T[[v]] <- as.numeric(T[[v]])
T$ran <- T$ran %in% c("TRUE", TRUE)
m <- merge(m, T[c("id", "ran", "a", "b", "c")], by = "id")
g <- m$ran
cc <- m$kind == "CONTROL"
cat(sprintf("cases %d (gated %d, CONTROL %d)\n", nrow(m), sum(g), sum(cc)))
rr <- function(x, y, w) sum(x[w]) / sum(y[w])
cat(sprintf("round to round, rellib-r31: summed %.3f; off: summed %.3f\n",
            sum(m$sec.y.r31) / sum(m$sec.x.r31),
            sum(m$sec.y.off) / sum(m$sec.x.off)))
cat(sprintf("check off / rellib-r31: gated summed %.3f median %.3f; controls summed %.3f median %.3f; all summed %.3f\n",
            rr(m$off, m$base, g), stats::median(m$off[g] / m$base[g]),
            rr(m$off, m$base, cc), stats::median(m$off[cc] / m$base[cc]),
            rr(m$off, m$base, rep(TRUE, nrow(m)))))
cat(sprintf("shipped (slot b) / rellib-r31: gated summed %.3f (limit %.3f) median %.3f (limit %.3f); controls summed %.3f (limit %.3f)\n",
            rr(m$b, m$base, g), 3.35 * 1.5, stats::median(m$b[g] / m$base[g]),
            3.43 * 1.5, rr(m$b, m$base, cc), 2.06 * 1.5))
o <- order(-m$off / m$base)
cat("largest check-off / rellib-r31 ratios:\n")
for (i in head(o, 8)) cat(sprintf("  %-28s %-8s off %.3fs r31 %.3fs ratio %.2f\n",
                                  m$id[i], m$kind[i], m$off[i], m$base[i],
                                  m$off[i] / m$base[i]))
cat("STARTCHK TBASE DONE\n")
