# Why does the glmmTMB route fail on d-alias-ri-reml?
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases("d-alias-ri-reml")[[1]]
d <- cs$data(cs$seed)
r <- tryCatch(cs$ref$indep(d), error = function(e) e)
print(r)
m <- glmmTMB::glmmTMB(y ~ x + (1 | g) + (1 | g2), data = d, REML = TRUE)
print(m$fit$par)
