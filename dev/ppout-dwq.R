# Lane ppout: brms 2.24.0's qdiscrete_weibull() at p = 0 (brms-ppout-5)
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("brms", as.character(packageVersion("brms")), "\n")
print(brms:::qdiscrete_weibull(c(0, 1e-12, 0.5), mu = 0.5, shape = 1.5))
print(brms:::pdiscrete_weibull(c(-1, 0), mu = 0.5, shape = 1.5))
