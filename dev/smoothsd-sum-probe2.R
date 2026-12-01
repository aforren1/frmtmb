# Lane smoothsd: summary of dev/smoothsd-out/probe2-*.txt. Per design:
# fits, smooth sds asked (not near zero), refits that gain more than
# 1e-3 from the stop and from the tape's start, and where they differ.
fs <- Sys.glob("dev/smoothsd-out/probe2-*.txt")
tol <- 1e-3
for (f in fs) {
  L <- grep("seed [0-9]+ ", readLines(f), value = TRUE)
  err <- grepl("ERROR", L)
  L <- L[!err]
  ks <- unlist(lapply(strsplit(L, " [|] "), `[`, -1))
  near <- grepl("[*] stop", ks)
  num <- function(re) as.numeric(sub(re, "\\1", ks))
  gs <- num(".* stop ([-0-9.naNA]+) .*")
  gt <- num(".* tape ([-0-9.naNA]+) .*")
  ts <- num(".* stop [-0-9.naNA]+ [(]([0-9.]+)s[)].*")
  tp <- num(".* tape [-0-9.naNA]+ [(]([0-9.]+)s[)].*")
  ft <- as.numeric(sub(".* t ([0-9.]+) .*", "\\1", L))
  a <- !near
  seeds_s <- sub(".* seed ([0-9]+) .*", "\\1", L)
  nk <- lengths(strsplit(L, " [|] ")) - 1
  sd_seed <- rep(seeds_s, nk)
  cat(sprintf(paste0("%-9s fits %d err %d sds %d asked %d | gain>tol stop %d ",
                     "tape %d | stop>tape+tol %d tape>stop+tol %d | ",
                     "median fit %.2fs, refit stop %.3fs tape %.3fs\n"),
              sub(".*probe2-(.*)[.]txt", "\\1", f), length(L), sum(err),
              length(ks), sum(a), sum(a & gs > tol, na.rm = TRUE),
              sum(a & gt > tol, na.rm = TRUE),
              sum(a & gs > gt + tol, na.rm = TRUE),
              sum(a & gt > gs + tol, na.rm = TRUE),
              median(ft), median(ts[a]), median(tp[a])))
  w <- which(a & (gs > tol | gt > tol))
  for (i in w) {
    cat(sprintf("    seed %s %s\n", sd_seed[i], ks[i]))
  }
}
