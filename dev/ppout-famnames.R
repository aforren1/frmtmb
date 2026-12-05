# Lane ppout: each core family object's own `family` string
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
for (f in list(gaussian(), student(), lognormal(), Gamma(link = "log"),
               exponential(), weibull(), Beta(), poisson(), negbinomial(),
               brmsfamily("negbinomial2"), geometric(), binomial(),
               bernoulli())) {
  cat(f$family, ":", paste(f$dpars, collapse = ","), "\n")
}
print(body(frmtmb:::fam_negbinomial2))
