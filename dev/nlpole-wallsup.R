# Lane nlpole: the guard-absent case of the new keep rule. Bernoulli band
# data whose pole sits ON a row: logit p = 2 / (x - x1), x1 the first row
# above the hole, y of that row 1. Approaching b = -x1 from inside the
# hole, that row's body runs to +infinity and its density to 1, so the
# likelihood has a supremum on the wall and no maximum in the hole. Each
# ROW: the default fit, the hole runs' ends (distance to the nearest wall,
# whether nl_wall_rises() refuses them), and the profile over b near the
# wall (a profiled by optimize()).
#   NLPOLE_ARM=before|after Rscript dev/nlpole-wallsup.R [seeds]
args <- commandArgs(trailingOnly = TRUE)
seeds <- if (length(args)) eval(parse(text = args[1])) else 1:5
source("dev/nlpole-common.R")
ends <- list()
if (arm == "after") {
  suppressMessages(trace("nl_wall_rises", exit = quote({
    .e <- get("ends", envir = globalenv())
    .e[[length(.e) + 1L]] <- c(c = unname(par[j]), rises = returnValue(),
                               walls = unname(walls))
    assign("ends", .e, envir = globalenv())
  }), print = FALSE, where = ns))
}
for (s in seeds) {
  d <- band_data(s)
  x1 <- min(d$x[d$x > 2])
  set.seed(500 + s)
  p <- plogis(2 / (d$x - x1))
  p[d$x == x1] <- 1
  d$y <- rbinom(nrow(d), 1, p)
  ends <- list()
  r <- tt(frm(band_form, data = d, family = bernoulli()))
  cat(sprintf("ROW seed %d x1 %.5f | ll %.6f code %s b %.6f | warn %s msg %s\n",
              s, x1, llv(r), if (iserr(r)) NA else r$opt$convergence,
              if (iserr(r)) NA else r$estimates$beta[2], wsum(r), msum(r)))
  for (m in attr(r, "m")) if (grepl("pole", m)) cat("   MSG", m, "\n")
  for (e in ends) {
    cat(sprintf("   END c %.7f dist below %.3g above %.3g rises %s\n",
                e[["c"]], e[["c"]] - e[["walls1"]], e[["walls2"]] - e[["c"]],
                as.logical(e[["rises"]])))
  }
  pb <- function(bb) {
    z <- 1 / (d$x + bb)
    optimize(function(a) sum(dbinom(d$y, 1, plogis(a * z), log = TRUE)),
             c(-200, 200), maximum = TRUE)$objective
  }
  hi <- -max(d$x[d$x < 2])
  bg <- -x1 + (hi + x1) * c(0.5, 0.1, 0.01, 1e-3, 1e-4, 1e-6)
  cat("   PROF b -> -x1:", paste(sprintf("%.6f", vapply(bg, pb, 1)),
                                 collapse = " "), "\n")
}
cat("DONE\n")
