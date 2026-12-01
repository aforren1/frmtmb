# Lane nlpole: items 5189 (a pole inside dense data) and 5199 (the hole
# run's keep rule), before and after. Each ROW: the default fit's logLik,
# code, b, conditions; GLOB the exact profile maximum (glob1(), gaussian
# a / (x + b)); short = GLOB - logLik. EV counts the objective and
# gradient evaluations of every optimize_obj() run, ESC those inside
# nl_pole_escape(); t the elapsed seconds of frm().
#   NLPOLE_ARM=before|after Rscript dev/nlpole-repro.R [sections]
# sections: dense (5189, review's dense design, seeds 1 to 3), dense2
# (seeds 4 to 13), loose (release review's loose design, seeds 1 to 12),
# near (5199, a pole 0.003 below the first row above the hole, seeds 1
# to 3), band (the 0.84.0 band data, seeds 1 to 3)
args <- commandArgs(trailingOnly = TRUE)
secs <- if (length(args)) strsplit(args[1], ",")[[1]] else
  c("dense", "dense2", "loose", "near", "band")
source("dev/nlpole-common.R")
n_ev <- 0; n_esc <- 0; n_run <- 0
in_esc <- function() {
  any(vapply(sys.calls(), function(cl) {
    is.call(cl) && identical(cl[[1L]], as.name("nl_pole_escape"))
  }, NA))
}
suppressMessages(trace("optimize_obj", exit = quote({
  ev <- returnValue()$evals %||% 0
  n_ev <<- n_ev + sum(ev)
  if (in_esc()) { n_esc <<- n_esc + sum(ev); n_run <<- n_run + 1 }
}), print = FALSE, where = ns))
row <- function(tag, d, glob) {
  n_ev <<- 0; n_esc <<- 0; n_run <<- 0
  t0 <- proc.time()[["elapsed"]]
  r <- tt(frm(band_form, data = d))
  el <- proc.time()[["elapsed"]] - t0
  if (iserr(r)) return(cat("ROW", tag, "| ERROR", r$msg, "\n"))
  ll <- llv(r)
  cat(sprintf(paste0("ROW %s | ll %.6f code %d b %.5f | warn %s msg %s | ",
                     "runs %d ESC %d EV %d t %.2f | GLOB %.6f at %.5f ",
                     "short %.3f\n"),
              tag, ll, r$opt$convergence, r$estimates$beta[2], wsum(r),
              msum(r), n_run, n_esc, n_ev, el, glob[1], glob[2],
              glob[1] - ll))
}
dense <- function(s, n = 400) {
  set.seed(s)
  x <- runif(n, 0, 4)
  data.frame(x = x, y = 1 / (x - 2) + rnorm(n, 0, 0.2))
}
if ("dense" %in% secs) for (s in 1:3) {
  d <- dense(s)
  row(paste("dense", s), d, glob1(d$x, d$y))
}
if ("dense2" %in% secs) for (s in 4:13) {
  d <- dense(s)
  row(paste("dense", s), d, glob1(d$x, d$y))
}
if ("loose" %in% secs) for (s in 1:12) {
  pole <- 1.3
  set.seed(930 + s)
  x <- runif(400, 0, 3)
  x <- x[abs(x - pole) > 0.5][1:50]
  d <- data.frame(x = x, y = 0.2 / (x - pole) + rnorm(50, 0, 1.5))
  row(paste("loose", s), d, glob1(d$x, d$y))
}
if ("near" %in% secs) for (s in 1:3) {
  d <- band_data(s)
  p <- min(d$x[d$x > 2]) - 0.003
  set.seed(s + 700)
  d$y <- 1 / (d$x - p) + rnorm(nrow(d), 0, 0.2)
  row(sprintf("near %d pole %.5f gap %.5f", s, p,
              median(diff(sort(unique(d$x))))), d, glob1(d$x, d$y))
}
if ("band" %in% secs) for (s in 1:3) {
  d <- band_data(s)
  row(paste("band", s), d, glob1(d$x, d$y))
}
cat("DONE\n")
