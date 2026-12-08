# Lane nlpole2: the escape's runs on two poles, a / ((x + b) * (x + c))
args <- commandArgs(trailingOnly = TRUE)
s <- if (length(args)) as.integer(args[1]) else 2L
source("dev/nlpole2-common.R")
set.seed(s)
x <- runif(400, 0, 4)
x <- x[abs(x - 1) > 0.25 & abs(x - 3) > 0.25]
d <- data.frame(x = x, y = 1 / ((x - 1) * (x - 3)) + rnorm(length(x), 0, 0.2))
suppressMessages(trace("optimize_obj", where = ns, print = FALSE,
  tracer = quote(if (!is.null(start_par)) cat("RUN from", sprintf("%.4g", start_par), "\n")),
  exit = quote(cat("   ->", sprintf("%.4g", returnValue()$par), "obj",
                   returnValue()$objective, "\n"))))
r <- frm(bf(y ~ a / ((x + b) * (x + c)), a + b + c ~ 1, nl = TRUE), data = d)
print(r$estimates$beta)
print(logLik(r))
