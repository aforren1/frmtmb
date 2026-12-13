setwd("C:/Users/adf44/source/r/frmtmb-wt-dcorpus")
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases("c-gausig-glm-a")[[1]]
sp <- cs$fit(cs$data(cs$seed), dry_run = "spec")
r <- sp$responses[[1]]
print(names(r))
str(r[setdiff(names(r), c("family"))], max.level = 1)
str(r$dpars, max.level = 2)
