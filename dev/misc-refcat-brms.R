# brms 2.24.0 on mixture(refcat = NA): default priors, Stan code of the
# mixing proportions, and the refusals. Usage: Rscript misc-refcat-brms.R <out>
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(brms))
sink(commandArgs(trailingOnly = TRUE)[1])
cat("brms", as.character(packageVersion("brms")), "\n")
set.seed(1234)
dat <- data.frame(y = c(rnorm(200), rnorm(100, 6)), x = rnorm(300))
mix_na <- mixture(gaussian, gaussian, refcat = NA)
f <- bf(y ~ 1, theta1 ~ x, theta2 ~ x)
print(default_prior(f, data = dat, family = mix_na))
code <- stancode(f, data = dat, family = mix_na)
cat(grep("theta", strsplit(code, "\n")[[1]], value = TRUE), sep = "\n")
show <- function(lab, expr) {
  r <- tryCatch({expr; "accepted"}, error = function(e) {
    paste("ERROR:", gsub("\n", " ", conditionMessage(e)))
  })
  cat(lab, ":", r, "\n")
}
show("refcat = NA, theta2 ~ x only", stancode(bf(y ~ 1, theta2 ~ x),
                                              data = dat, family = mix_na))
show("refcat = NA, no theta formula", stancode(bf(y ~ 1), data = dat,
                                               family = mix_na))
show("refcat = 'a'", mixture(gaussian, gaussian, refcat = "a"))
show("refcat = 1", mixture(gaussian, gaussian, refcat = 1))
sink()
