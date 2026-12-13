# Copied from lane nestq's dev/nestq-acc.R for the 0.89.0 consolidation: the logs
# are read from the directory given (dev/rel089-kt/out/nestq), where "lane"
# is the merged build (rellib-r30) and "r29" the lane's own base log.
#   Rscript dev/rel089-kt/nestq-nestq-acc.R <dir>
D <- commandArgs(TRUE)[1]
# Lane nestq: the acceptance counts of dev/nestq-dstarts-nest.R on both
# builds against the references of dev/nestq-limit.R (the lower of route
# I's interior end and the closed-form half-normal limit). Reads logs only.
# Run: Rscript dev/nestq-acc.R   (any R; no package needed)
rl <- grep("REFERENCE", readLines(file.path(D, "nestq-limit.log")), value = TRUE)
ref <- setNames(as.numeric(sapply(strsplit(trimws(rl), " +"), `[[`, 3)),
                sapply(strsplit(trimws(rl), " +"), `[[`, 2))
cat("references (-logLik):\n"); print(ref, digits = 12)
read_runs <- function(build) {
  x <- readLines(file.path(D, sprintf("nestq-dstarts-%s.log", build)))
  i <- grep("^SUMMARY", x)
  tb <- read.table(text = x[(i + 1):(i + 11)], header = TRUE)
  main <- data.frame(build = build, set = "seeds", seed = tb$seed, arm = tb$arm,
                     k = NA, alpha = tb$alpha, reported = tb$reported, code = tb$code)
  ulp <- NULL
  for (s in c("20261209", "20261212")) {
    j <- grep(paste0("^seed ", s, " +true optimum"), x)
    t2 <- read.table(text = x[(j + 1):(j + 21)], header = TRUE)
    ulp <- rbind(ulp, data.frame(build = build, set = "ulp", seed = as.integer(s),
                                 arm = "alpha0", k = t2$k, alpha = t2$alpha,
                                 reported = t2$reported, code = t2$code))
  }
  rbind(main, ulp)
}
runs <- rbind(read_runs("r29"), read_runs("lane"))
runs$ref <- ref[as.character(runs$seed)]
# positive: the reported logLik is above the reference maximum
runs$above <- runs$ref - runs$reported
runs$right <- abs(runs$reported - runs$ref) <= 1e-3
cat("\nper run, data seeds (above = reference - reported objective):\n")
print(runs[runs$set == "seeds", c("build", "seed", "arm", "alpha", "reported", "ref", "above", "right")],
      digits = 8, row.names = FALSE)
cat("\ncounts (above by > 1e-4 / right within 1e-3), by build and set:\n")
for (b in c("r29", "lane")) for (st in c("seeds", "ulp")) for (s in unique(runs$seed[runs$set == st])) {
  r <- runs[runs$build == b & runs$set == st & runs$seed == s, ]
  cat(sprintf("  %-4s %-5s seed %s: runs %2d, above %2d (max above %+.4f), right %2d\n",
              b, st, s, nrow(r), sum(r$above > 1e-4), max(r$above), sum(r$right)))
}
for (b in c("r29", "lane")) {
  r <- runs[runs$build == b & (runs$set == "seeds" | runs$seed == 20261209), ]
  cat(sprintf("ACCEPT %s: 5 seeds x 2 arms + 20 ulp draws of 20261209 = %d runs, reported logLik above the reference on %d (max %+.4f)\n",
              b, nrow(r), sum(r$above > 1e-4), max(r$above)))
}
key <- c("set", "seed", "arm", "k")
m <- merge(runs[runs$build == "r29", c(key, "right", "reported")],
           runs[runs$build == "lane", c(key, "right", "reported")], by = key,
           suffixes = c(".r29", ".lane"))
cat(sprintf("RIGHT: right on r29 %d; of them right on the lane %d\n",
            sum(m$right.r29), sum(m$right.r29 & m$right.lane)))
print(m[m$right.r29 & m$set == "seeds", ], digits = 10, row.names = FALSE)
cat(sprintf("ulp seed 20261212: right on r29 %d of 20, right on lane %d of 20\n",
            sum(m$right.r29[m$set == "ulp" & m$seed == 20261212]),
            sum(m$right.lane[m$set == "ulp" & m$seed == 20261212])))
# the interior local maximum (route I's value), which differs from the
# reference where the supremum is the half-normal limit
il <- grep("route I", c(readLines(file.path(D, "nestq-ref-a.log")), readLines(file.path(D, "nestq-ref-b.log"))), value = TRUE)
sl <- grep("^seed ", c(readLines(file.path(D, "nestq-ref-a.log")), readLines(file.path(D, "nestq-ref-b.log"))), value = TRUE)
iref <- setNames(as.numeric(sub(".*value +([0-9.]+).*", "\\1", il)), sub("seed ", "", sl))
cat("\ninterior local maxima (route I):\n"); print(iref, digits = 12)
runs$iref <- iref[as.character(runs$seed)]
runs$iright <- abs(runs$reported - runs$iref) <= 1e-3
for (b in c("r29", "lane")) for (st in c("seeds", "ulp")) for (s in unique(runs$seed[runs$set == st])) {
  r <- runs[runs$build == b & runs$set == st & runs$seed == s, ]
  cat(sprintf("  vs interior: %-4s %-5s seed %s: runs %2d, above %2d, within 1e-3 %2d (|gap| %.2g to %.2g)\n",
              b, st, s, nrow(r), sum(r$iref - r$reported > 1e-4), sum(r$iright),
              min(abs(r$reported - r$iref)), max(abs(r$reported - r$iref))))
}
cat("done\n")
