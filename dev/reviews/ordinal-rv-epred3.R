b <- readRDS("dev/reviews/ordinal-rv-out/epred-base.rds")
l <- readRDS("dev/reviews/ordinal-rv-out/epred-lane.rds")
for (nm in c("acat_probit_gr", "cratio_probit_gr")) {
  cat(nm, "base:", substr(paste(b[[nm]]$osa), 1, 150)[1], "\n")
  cat(nm, "lane:", substr(paste(l[[nm]]$osa), 1, 150)[1], "\n")
}
