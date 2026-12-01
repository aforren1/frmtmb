# Review of lane nlpole: how often nl_wall_rises() refuses a run on a
# gaussian body, where the likelihood falls to -Inf at every row's pole
# (so a gap always holds a maximum of its 1-D cut, and a refusal there is
# never a proof that the gap has none). Also the fits' shortfall.
#   Rscript dev/reviews/nlpole-review-wallscan.R <design> <seeds>
args <- commandArgs(trailingOnly = TRUE)
design <- args[1]
seeds <- eval(parse(text = args[2]))
source("dev/reviews/nlpole-review-common.R")
form <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
prof <- function(x, y, b) {
  z <- 1 / (x + b)
  a <- sum(y * z) / sum(z^2)
  n <- length(y)
  -n / 2 * (log(2 * pi * sum((y - a * z)^2) / n) + 1)
}
ref <- function(x, y) {
  w <- sort(-x)
  iv <- rbind(cbind(w[-length(w)], w[-1]), c(w[1] - 100, w[1]),
              c(w[length(w)], w[length(w)] + 100))
  best <- c(-Inf, NA)
  for (i in seq_len(nrow(iv))) {
    if (iv[i, 2] - iv[i, 1] <= 0) next
    o <- optimize(function(b) prof(x, y, b), iv[i, ], maximum = TRUE,
                  tol = 1e-13)
    if (o$objective > best[1]) best <- c(o$objective, o$maximum)
  }
  best
}
calls <- list()
suppressMessages(trace("nl_wall_rises", exit = quote({
  calls[[length(calls) + 1L]] <<- list(v = returnValue(),
                                       pj = par[j], walls = walls)
}), print = FALSE, where = ns))
gen <- function(s) {
  set.seed(s)
  if (design == "dense") {
    x <- runif(400, 0, 4)
    return(data.frame(x = x, y = 1 / (x - 2) + rnorm(400, 0, 0.2)))
  }
  if (design == "dense1") {
    x <- runif(400, 0, 4)
    return(data.frame(x = x, y = 1 / (x - 2) + rnorm(400, 0, 1)))
  }
  if (design == "dense50") {
    x <- runif(50, 0, 4)
    return(data.frame(x = x, y = 1 / (x - 2) + rnorm(50, 0, 0.2)))
  }
  if (design == "near") {
    x <- runif(400, 0, 4)
    x <- x[abs(x - 2) > 0.3]
    p <- min(x[x > 2]) - 0.003
    return(data.frame(x = x, y = 1 / (x - p) + rnorm(length(x), 0, 0.2)))
  }
  stop("design")
}
tot <- c(fits = 0, short = 0, refused_wall = 0, calls = 0, true = 0)
for (s in seeds) {
  d <- gen(s)
  g <- ref(d$x, d$y)
  calls <- list()
  r <- tt(frm(form, data = d))
  sh <- g[1] - ll(r)
  nt <- sum(vapply(calls, function(z) isTRUE(z$v), NA))
  wallmsg <- any(grepl("against the pole of a row", attr(r, "mt")))
  tot <- tot + c(1, sh > 1e-3, wallmsg, length(calls), nt)
  cat(sprintf(paste0("SCAN %s %d | short %.4f code %s | wall_rises calls %d",
                     " TRUE %d | wallmsg %s | warn %s msg %s\n"),
              design, s, sh, r$opt$convergence, length(calls), nt, wallmsg,
              cls(r, "w"), cls(r, "m")))
  for (z in calls) if (isTRUE(z$v)) {
    cat(sprintf("   TRUE at %.9f walls %s | ref b %.9f\n", z$pj,
                paste(sprintf("%.9f", z$walls), collapse = " "), g[2]))
  }
}
cat("TOTAL", design, paste(names(tot), tot, collapse = " "), "\n")
cat("DONE\n")
