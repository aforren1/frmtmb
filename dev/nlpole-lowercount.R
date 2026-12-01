# Lane nlpole, fix round 1 (review finding 4): how often a gap run ends
# with a lower point toward a wall, so that nl_pole_escape() runs on from
# it, and what that run ends as. Counts nl_wall_rises() answers by kind
# (lower, wall, level both = FALSE with no rise, maximum) on: separated
# bernoulli band data seeds 2 to 4; the review's binnear designs
# (binomial and bernoulli, seeds 1 to 5); dense seeds 1 to 3.
#   Rscript dev/nlpole-lowercount.R
source("dev/nlpole-common.R")
cnt <- new.env()
reset <- function() { cnt$lower <- 0L; cnt$true <- 0L; cnt$false <- 0L }
suppressMessages(trace("nl_wall_rises", exit = quote({
  .r <- returnValue()
  .e <- get("cnt", envir = globalenv())
  if (!is.null(attr(.r, "lower"))) .e$lower <- .e$lower + 1L else
    if (isTRUE(.r)) .e$true <- .e$true + 1L else .e$false <- .e$false + 1L
}), print = FALSE, where = ns))
row <- function(tag, expr) {
  reset()
  r <- tt(expr)
  cat(sprintf("ROW %s | ll %.6f warn %s msg %s | lower %d wall %d other %d\n",
              tag, llv(r), wsum(r), msum(r), cnt$lower, cnt$true,
              cnt$false))
}
for (s in 2:4) {
  d <- band_data(s)
  d$y <- as.integer(d$x > 2)
  row(paste("sep", s), frm(band_form, data = d, family = bernoulli()))
}
fb <- bf(y | trials(n) ~ a / (x + b), a + b ~ 1, nl = TRUE)
for (tr in c(20, 1)) for (s in 1:5) {
  set.seed(s)
  x <- runif(300, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  p0 <- min(x[x > 2]) - 0.003
  set.seed(s + 900)
  d <- data.frame(x = x, n = tr)
  d$y <- rbinom(nrow(d), tr, plogis(1 / (x - p0)))
  row(sprintf("binnear n%d %d", tr, s),
      if (tr == 20) frm(fb, data = d, family = binomial()) else
        frm(band_form, data = d, family = bernoulli()))
}
for (s in 1:3) {
  set.seed(s)
  x <- runif(400, 0, 4)
  d <- data.frame(x = x, y = 1 / (x - 2) + rnorm(400, 0, 0.2))
  row(paste("dense", s), frm(band_form, data = d))
}
cat("DONE\n")
