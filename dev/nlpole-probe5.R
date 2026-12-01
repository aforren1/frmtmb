# Lane nlpole: the near-wall design (5199), seeds 1 to 3. The fit from the
# pole (nl_starts = FALSE) warns that standard errors are not available;
# the default fit, which reaches the same maximum through the hole run,
# does not. Print both: logLik, code, message, par, max |gradient|, the
# SEs, the warnings; and the exact profile over b near the end.
source("dev/nlpole-common.R")
show <- function(tag, r) {
  g <- r$obj$gr(r$opt$par)
  se <- tryCatch(sqrt(diag(suppressWarnings(vcov(r)))), error = function(e) NA)
  cat(sprintf("%s | ll %.10f code %d (%s) par %s grad %s se %s | warn %s msg %s\n",
              tag, llv(r), r$opt$convergence, r$opt$message,
              paste(format(r$opt$par, digits = 12), collapse = " "),
              paste(signif(g, 3), collapse = " "),
              paste(signif(se, 3), collapse = " "), wsum(r), msum(r)))
  for (w in attr(r, "w")) cat("   WARN", substr(w, 1, 250), "\n")
}
for (s in 1:3) {
  d <- band_data(s)
  p <- min(d$x[d$x > 2]) - 0.003
  set.seed(s + 700)
  d$y <- 1 / (d$x - p) + rnorm(nrow(d), 0, 0.2)
  r <- tt(frm(band_form, data = d))
  show(paste("NEAR", s, "default"), r)
  q <- tt(frm(band_form, data = d, start = list(beta = c(1, -p)),
              control = frmtmb_control(nl_starts = FALSE)))
  show(paste("NEAR", s, "from pole"), q)
  g <- glob1(d$x, d$y)
  cat(sprintf("   GLOB %.10f at b %.10f | dist to wall %.3g\n", g[1], g[2],
              g[2] + min(d$x[d$x > 2])))
}
