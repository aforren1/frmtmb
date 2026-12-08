# Reviewer of lane nlpole2: bodies with three and four poles, one fit per
# process (arm from RV_ARM; driver interleaves the arms). Args: poles seed.
# y = 1 / prod(x - p_k) + N(0, 0.2), x in U(0, 4) without rows within 0.2
# of a pole. Prints the default fit's value, time, and the profile
# maximum (optim from the truth, a and sigma out in closed form).
args <- commandArgs(TRUE)
np <- as.integer(args[1]); s <- as.integer(args[2])
source("C:/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/reviews/nlpole2-rv-common.R")
poles <- list(`3` = c(0.5, 2, 3.5), `4` = c(0.4, 1.4, 2.6, 3.6))[[as.character(np)]]
set.seed(s)
x <- runif(500, 0, 4)
for (p in poles) x <- x[abs(x - p) > 0.2]
yt <- 1 / Reduce(`*`, lapply(poles, function(p) x - p))
d <- data.frame(x = x, y = yt + rnorm(length(x), 0, 0.2))
nm <- c("b", "c", "e", "f")[seq_along(poles)]
den <- paste0("(x + ", nm, ")", collapse = " * ")
f <- bf(as.formula(paste0("y ~ a / (", den, ")")),
        as.formula(paste0("a + ", paste(nm, collapse = " + "), " ~ 1")), nl = TRUE)
prof <- function(q) {
  z <- 1 / Reduce(`*`, lapply(q, function(v) x + v))
  a <- sum(d$y * z) / sum(z * z)
  rss <- sum((d$y - a * z)^2)
  -length(x) / 2 * (log(2 * pi * rss / length(x)) + 1)
}
o <- optim(-poles, function(q) -prof(q), control = list(reltol = 1e-14, maxit = 5000))
ev <- 0L
if (arm == "after") {
  suppressMessages(trace("nl_pole_escape", where = ns, print = FALSE,
                         tracer = quote(ev <<- ev + 1L)))
} else {
  suppressMessages(trace("nl_pole_escape", where = ns, print = FALSE,
                         tracer = quote(ev <<- ev + 1L)))
}
t0 <- proc.time()[["elapsed"]]
q <- tt(frm(f, data = d))
el <- proc.time()[["elapsed"]] - t0
cat(sprintf("CHAIN poles %d seed %d arm %s | ll %.6f code %s | max %.6f short %.3f | escapes %d | warn %s msg %s | coefs %s | t %.2f\n",
            np, s, arm, llv(q), if (iserr(q)) "ERR" else q$opt$convergence,
            -o$value, -o$value - llv(q), ev, wsum(q), msum(q),
            if (iserr(q)) q$msg else paste(sprintf("%.4g", sort(q$estimates$beta[-1])), collapse = ","),
            el))
for (m in attr(q, "m")) if (grepl("start", m)) cat("   MSG", substr(m, 1, 600), "\n")
