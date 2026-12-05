# Lane ordbeta, probe 8: ar() with ordbeta in brms 2.24.0 (Stan code)
# and in frmtmb (a fit). Output: dev/ordbeta-out/probe8.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(brms); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")
set.seed(8)
n <- 200
d <- data.frame(x = rnorm(n), t = seq_len(n))
e <- as.numeric(stats::arima.sim(list(ar = 0.5), n, sd = 0.4))
mu <- plogis(0.2 + 0.5 * d$x + e)
m <- qlogis(mu)
v <- runif(n)
d$y <- ifelse(v < plogis(-1.8 - m), 0, ifelse(v >= plogis(1.5 - m), 1,
              rbeta(n, mu * 8, (1 - mu) * 8)))
sc <- tryCatch(brms::stancode(brms::bf(y ~ x + ar(time = t)), data = d,
                              family = brms::ordbeta()),
               error = function(e) paste("ERROR:", conditionMessage(e)))
lines <- strsplit(sc, "\n")[[1]]
cat("brms: ", if (startsWith(sc, "ERROR")) sc else
  paste(grep("ar\\[|inv_logit\\(mu\\)|mu\\[n\\] \\+=|err\\[n\\]|Err", lines,
             value = TRUE), collapse = "\n"), "\n")
f <- tryCatch(frm(bf(y ~ x + ar(time = t)), family = frmtmb::ordbeta(),
                  data = d), error = function(e) e)
if (inherits(f, "error")) cat("frmtmb: ERROR", conditionMessage(f), "\n") else {
  print(summary(f))
}
cat("DONE\n")
