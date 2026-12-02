# Review of lane ordmix: does logLik() equal minus the objective at the
# reported optimum on the weighted fits (opt$objective is multiplied back
# by the scale)? Reads dev/reviews/ordmix-rv-w.R's part W output.
#   Rscript dev/reviews/ordmix-rv-llobj.R
o <- "dev/rel086-log/kt/ordmix-out/rv"
for (arm in c("base", "lane")) {
  w <- readRDS(file.path(o, paste0("w-", arm, "-W.rds")))
  ok <- vapply(w, function(r) is.null(r$err) && is.null(r$prior_note), NA)
  rel <- vapply(w[ok], function(r) abs(r$obj - r$fnv) / abs(r$fnv), 0)
  nid <- sum(vapply(w[ok], function(r) identical(r$obj, r$fnv), NA))
  # a fit with a prior reports logLik without the prior, so ll is not -obj
  llrel <- vapply(w[ok], function(r) abs(-r$ll - r$obj) / abs(r$obj), 0)
  noprior <- !grepl("^W prior ", names(w)[ok])
  cat(arm, ": fits", sum(ok), "| opt$objective identical to obj$fn(par) on",
      nid, "| max rel |objective - fn(par)|", format(max(rel), digits = 3),
      "| max rel |-logLik - objective| without a prior",
      format(max(llrel[noprior]), digits = 3), "\n")
}
cat("ORDMIX-RV llobj done\n")
