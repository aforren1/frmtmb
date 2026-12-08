# Lane nlpole2: a gap with two interior maxima of the profile in b (two
# poles of opposite sign in one hole of x), fitted with a / (x + b): the
# answers of nl_wall_rises() (lower point, wall end, FALSE) and the
# default fit against the exact maximum over every gap.
# y = 1 / (x - 1.85) - 1 / (x - 2.15) + N(0, 0.2), 400 rows of U(0, 4)
# without |x - 2| < 0.3.
# NLPOLE2_ARM=before|after Rscript dev/nlpole2-lower.R <seeds> <p1> <p2> <s2>
args <- commandArgs(trailingOnly = TRUE)
seeds <- if (length(args)) eval(parse(text = args[1])) else 1:3
p1 <- if (length(args) > 1) as.numeric(args[2]) else 1.85
p2 <- if (length(args) > 2) as.numeric(args[3]) else 2.15
s2 <- if (length(args) > 3) as.numeric(args[4]) else -1
source("dev/nlpole2-common.R")
cnt <- new.env()
suppressMessages(trace("nl_wall_rises", where = ns, print = FALSE,
  exit = quote({
    rv <- returnValue()
    cat(sprintf("   WALLRISES b %.5f walls %s -> %s\n", par[j],
                paste(sprintf("%.4f", walls), collapse = " "), format(rv)))
  })))
for (s in seeds) {
  set.seed(s)
  x <- runif(400, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  d <- data.frame(x = x, y = 1 / (x - p1) + s2 / (x - p2) +
                    rnorm(length(x), 0, 0.2))
  g <- glob_w(d$x, d$y)
  r <- tt(frm(bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE), data = d))
  cat(sprintf(paste0("LOWER seed %d | ll %.6f b %.5f warn %s msg %s | ",
                     "GLOB %.6f at b %.5f | short %.3f\n"), s, llv(r),
              if (iserr(r)) NA else r$estimates$beta[2], wsum(r), msum(r),
              g[1], -g[2], g[1] - llv(r)))
}
cat("DONE\n")
