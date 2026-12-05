# Lane gpby (round of 2026-12-03), item 3: summary of dev/gpby-r87-cost3.R
# (the review's gp-rv-cost3.R): per row the wall of the build ("real")
# and of the start mocked off ("off"), the time inside
# gp_profile_relin() ("prof"), and from the copy's step log the number of
# ladders, steps and objective evaluations, and how many evaluations fell
# in each kind of step: the first step of a direction (run to
# convergence), the later steps (capped), and down steps past the 6th.
#   Rscript dev/gpby-r87-cost3sum.R <log>
l <- grep("^COST2 ", readLines(commandArgs(TRUE)[1]), value = TRUE)
num <- function(re, s) as.numeric(sub(re, "\\1", regmatches(s, regexpr(re, s))))
tab <- do.call(rbind, lapply(l, function(s) {
  w <- regmatches(s, regexec(
    "wall real (\\S+) copy (\\S+) early (\\S+) off (\\S+)", s))[[1]]
  ll <- regmatches(s, regexec(
    "ll real (\\S+) copy (\\S+) early (\\S+) off (\\S+)", s))[[1]]
  pr <- as.numeric(regmatches(s, regexec("prof real (\\S+)", s))[[1]][2])
  st <- sub(" \\| esteps.*$", "", sub("^.*\\| steps ", "", s))
  st <- strsplit(st, " ")[[1]]
  dir <- substr(st, 1, 1)
  k <- as.integer(sub("^[ud](\\d+):.*$", "\\1", st))
  ev <- as.integer(sub("^.*/ev(\\d+)/.*$", "\\1", st))
  key <- paste(strsplit(s, " ")[[1]][3:5], collapse = " ")
  data.frame(row = key, real = as.numeric(w[2]), off = as.numeric(w[5]),
             prof = pr, ll_real = as.numeric(ll[2]),
             ll_off = as.numeric(ll[5]),
             ladders = sum(dir == "u" & k == 1L), steps = length(st),
             ev = sum(ev), ev_first = sum(ev[k == 1L]),
             ev_later = sum(ev[k > 1L]),
             ev_down7 = sum(ev[dir == "d" & k > 6L]),
             above = sum(grepl("/ab[0-9]", st)))
}))
for (n in c("40", "80", "all")) {
  i <- if (n == "all") rep(TRUE, nrow(tab)) else grepl(paste0(" ", n, " "),
                                                         paste0(tab$row, " "))
  t <- tab[i, ]
  cat(sprintf(paste("GAMMASUM n %s rows %d | wall real %.2f off %.2f ratio",
                    "%.3f | prof %.2f (%.3f of real) | ladders %d steps %d",
                    "evals %d: first steps %d, later %d, down past 6th %d",
                    "| rows moved %d (real above off by 1e-3)\n"),
              n, nrow(t), sum(t$real), sum(t$off), sum(t$real) / sum(t$off),
              sum(t$prof), sum(t$prof) / sum(t$real), sum(t$ladders),
              sum(t$steps), sum(t$ev), sum(t$ev_first), sum(t$ev_later),
              sum(t$ev_down7), sum(t$ll_real > t$ll_off + 1e-3)))
}
for (j in which(tab$ll_real > tab$ll_off + 1e-3 | tab$above > 0)) {
  cat(sprintf("  MOVED %s | real %.6f off %.6f | ladders %d steps %d evals %d\n",
              tab$row[j], tab$ll_real[j], tab$ll_off[j], tab$ladders[j],
              tab$steps[j], tab$ev[j]))
}
cat("lane short of off:", sum(tab$ll_real < tab$ll_off - 1e-3), "\n")
