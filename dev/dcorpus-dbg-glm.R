# Why does the glmmTMB route fail on GLM controls (no random effect)?
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases("c-gau-glm-a")[[1]]
d <- cs$data(cs$seed)
r <- tryCatch(cs$ref$indep(d), error = function(e) e)
print(r)
