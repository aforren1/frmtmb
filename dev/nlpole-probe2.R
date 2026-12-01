# Lane nlpole: the code of the dense fits. For dense seeds 1, 2, 4: the
# default fit (after), and the fit from (1, -2) with nl_starts = FALSE on
# the same build: code, message, max |gradient|, SE of b.
source("dev/nlpole-common.R")
dense <- function(s, n = 400) {
  set.seed(s)
  x <- runif(n, 0, 4)
  data.frame(x = x, y = 1 / (x - 2) + rnorm(n, 0, 0.2))
}
show <- function(tag, r) {
  g <- max(abs(r$obj$gr(r$opt$par)))
  se <- tryCatch(sqrt(diag(suppressWarnings(vcov(r)))), error = function(e) NA)
  cat(sprintf("%s | ll %.8f code %d (%s) maxgrad %.3g se %s | warn %s msg %s\n",
              tag, llv(r), r$opt$convergence, r$opt$message, g,
              paste(signif(se, 3), collapse = " "), wsum(r), msum(r)))
}
for (s in c(1, 2, 4)) {
  d <- dense(s)
  show(paste("dense", s, "default"), tt(frm(band_form, data = d)))
  show(paste("dense", s, "from (1,-2)"),
       tt(frm(band_form, data = d, start = list(beta = c(1, -2)),
              control = frmtmb_control(nl_starts = FALSE))))
}
