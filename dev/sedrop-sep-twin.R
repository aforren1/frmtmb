# Lane sedrop (round R1): the twins of the corpus case d-sep-linear-prior
# where the prior condition is absent, on the case's 20 ulp draws.
#   Rscript dev/sedrop-sep-twin.R <library list, ";"-separated>
# Run from the worktree root. Twin "flat": the same call with no prior
# (the slope's prior is flat, improper). Twin "other": y ~ z + w, w a
# standard normal column drawn after the case's data (seed 801 + 1000),
# with normal(0, 2) on w only, a coefficient the separating direction
# does not move. Counts the draws that warn frmtmb_separation.
lib <- commandArgs(TRUE)[1]
source("dev/sedrop-corpus/lib.R")
fc_setup(lib)
cs <- fc_load_cases("d-sep-linear-prior")[[1]]
grab <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, class(x)[1L]); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
res <- list()
for (k in 0:19) {
  d <- fc_draw_data(cs, k)
  set.seed(801 + 1000)
  d$w <- rnorm(nrow(d))
  rf <- grab(frm(bf(y ~ z), data = d, family = bernoulli()))
  ro <- grab(frm(bf(y ~ z + w), data = d, family = bernoulli(),
                 prior = prior(normal(0, 2), class = "b", coef = "w")))
  rp <- grab(cs$fit(d))
  res[[length(res) + 1L]] <- data.frame(
    k = k,
    flat = paste(rf$w, collapse = ";"),
    flat_conv = rf$value$opt$convergence,
    other = paste(ro$w, collapse = ";"),
    prior = paste(rp$w, collapse = ";"))
}
res <- do.call(rbind, res)
print(res)
cat("separation on twin flat:", sum(grepl("frmtmb_separation", res$flat)),
    "of", nrow(res), "\n")
cat("separation on twin other:", sum(grepl("frmtmb_separation", res$other)),
    "of", nrow(res), "\n")
cat("separation on the case (prior on the slope):",
    sum(grepl("frmtmb_separation", res$prior)), "of", nrow(res), "\n")
