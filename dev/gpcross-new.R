# Two builds on fresh rows of the gaussian classes of dev/gpjoint-data.R:
# the objective, the time and the level of each default fit.
#   Rscript dev/gpcross-new.R <libs;...> <tag> <shard> <shards> <seeds, as 11:14>
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1]], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb)); source("dev/gpjoint-data.R")
g <- rbind(expand.grid(set = "rv", cl = c("by3", "by3u", "byhn", "byiso", "aniso1", "zby"), cn = names(gpj_curves), n = c(40, 80), seed = eval(parse(text = a[5]))),
           expand.grid(set = "lane", cl = c("byc", "twoc"), cn = names(gpj_curves), n = c(40, 80), seed = eval(parse(text = a[5]))))
g <- g[order(g$n, decreasing = TRUE), ]
for (i in which(seq_len(nrow(g)) %% as.integer(a[4]) == as.integer(a[3]))) {
  r <- lapply(g[i, ], function(v) if (is.factor(v)) as.character(v) else v); w <- gpj_row(r$set, r$cl, r$cn, r$n, r$seed); k <- character()
  t <- system.time(f <- withCallingHandlers(tryCatch(frm(w$fo, data = w$d, family = w$fam), error = function(e) NULL),
    warning = function(c) { k <<- c(k, class(c)[1]); invokeRestart("muffleWarning") }, message = function(c) invokeRestart("muffleMessage")))[[3]]
  cat("GN", a[2], paste(unlist(r), collapse = "_"), if (is.null(f)) "NA" else format(f$opt$objective, digits = 10), round(t, 2), round(sum(unlist(f$cache$cert_starts$seconds)), 2), f$cert$level, paste(c(k, "-"), collapse = ","), "\n")
}
