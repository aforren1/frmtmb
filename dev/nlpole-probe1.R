# Lane nlpole: what the frame holds for a body's response (y, trials) and
# the cost of one objective evaluation. NLPOLE_ARM=before
source("dev/nlpole-common.R")
set.seed(1)
x <- runif(400, 0, 4)
d <- data.frame(x = x, y = 1 / (x - 2) + rnorm(400, 0, 0.2))
fit <- frm(band_form, data = d)
lp <- Filter(function(q) !is.null(q$nl_body), fit$frame$linpreds)[[1L]]
str(lp[c("resp", "dpar", "par", "link")], max.level = 1)
str(fit$frame$y, max.level = 1)
str(fit$frame$aterm_values, max.level = 2)
d$nt <- 10L
d$yb <- rbinom(400, 10, 0.4)
fb <- frm(bf(yb | trials(nt) ~ a / (x + b), a + b ~ 1, nl = TRUE),
          data = d, family = binomial())
lpb <- Filter(function(q) !is.null(q$nl_body), fb$frame$linpreds)[[1L]]
str(lpb[c("resp", "dpar", "par")], max.level = 1)
str(fb$frame$y, max.level = 1)
str(fb$frame$aterm_values, max.level = 2)
p <- fit$opt$par
t0 <- proc.time()[["elapsed"]]
for (i in 1:2000) fit$obj$fn(p)
cat("fn per eval (s):", (proc.time()[["elapsed"]] - t0) / 2000, "\n")
t0 <- proc.time()[["elapsed"]]
for (i in 1:2000) fit$obj$gr(p)
cat("gr per eval (s):", (proc.time()[["elapsed"]] - t0) / 2000, "\n")
