# Lane ordinal, fix round 1: rewrap two comment lines past 80 columns.
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/families.R"
x <- readLines(f)
i <- grep("and eta = -1000 read NaN where$", x)
stopifnot(length(i) == 1)
x <- c(x[1:(i - 1)],
       "#' is not a double (cumulative(\"cloglog\") at y = 1 and eta = -1000",
       "#' read NaN where its log probability is 0; dev/ordinal-r87-probe.R).",
       x[(i + 2):length(x)])
j <- grep("past eta = 709.8), and every category was$", x, fixed = FALSE)
stopifnot(length(j) == 1)
x <- c(x[1:(j - 1)],
       "#' once one of them is (cloglog's, -exp(eta), past eta = 709.8), and",
       "#' every category was then `-Inf + Inf` = NaN where the top category's",
       "#' log-probability is 0 (dev/ordinal-r87-probe.R).",
       x[(j + 3):length(x)])
writeLines(x, f)
cat("EDIT9 DONE\n")
