# rel085 key-table copy (lane smoothsd) of dev/smoothsd-sum-nomove.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - none (the queue names the two nomove logs on the command line)
# ----- original script follows -----
# Lane smoothsd: summary of dev/smoothsd-out/nomove-*.txt (or the files
# named on the command line). Per design: fits, moved, identical among
# the unmoved, and the time per fit with the refit off and on (median,
# 90th percentile, seconds), the arms interleaved in one process.
a <- commandArgs(TRUE)
fs <- if (length(a)) a else Sys.glob("dev/smoothsd-out/nomove-*.txt")
L <- unlist(lapply(fs, readLines))
L <- grep(" seed [0-9]+ off ", L, value = TRUE)
id <- sub(" seed.*", "", L)
num <- function(re) as.numeric(sub(re, "\\1", L))
toff <- num(".* t_off ([0-9.]+) .*")
ton <- num(".* t_on ([0-9.]+) .*")
moved <- !grepl("moved -$", L)
same <- grepl("identical TRUE", L)
q <- function(x, p) unname(stats::quantile(x, p, type = 7))
cat(sprintf("%-9s %5s %5s %9s | %6s %6s | %6s %6s\n", "design", "fits",
            "moved", "identical", "med0", "p90_0", "med1", "p90_1"))
for (d in c(unique(id), "ALL")) {
  i <- if (d == "ALL") rep(TRUE, length(L)) else id == d
  cat(sprintf("%-9s %5d %5d %4d of %2d | %6.3f %6.3f | %6.3f %6.3f\n", d,
              sum(i), sum(moved[i]), sum(same[i & !moved]),
              sum(i & !moved), median(toff[i]), q(toff[i], 0.9),
              median(ton[i]), q(ton[i], 0.9)))
}
cat(sprintf("moved and identical: %d; unmoved and not identical: %d\n",
            sum(moved & same), sum(!moved & !same)))
