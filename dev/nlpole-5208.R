# Lane nlpole: item 5208. Separated bernoulli band data (y = 1 for x > 2),
# a / (x + b) from the far start (1221, -2.01): logLik, code, standard
# errors, conditions, and the SE check's analysis (tier, lost); then the
# same data from (1, -2). Seeds 2 to 4.
#   NLPOLE_ARM=before|after Rscript dev/nlpole-5208.R
source("dev/nlpole-common.R")
show <- function(tag, r) {
  if (iserr(r)) return(cat(tag, "| ERROR", substr(r$msg, 1, 200), "\n"))
  se <- tryCatch(sqrt(diag(suppressWarnings(vcov(r)))), error = function(e) NA)
  an <- tryCatch(ns$se_fit_analysis(r, force = TRUE), error = function(e) NULL)
  H <- tryCatch(optimHess(r$opt$par, r$obj$fn, r$obj$gr),
                error = function(e) NULL)
  cat(sprintf(paste0("%s | ll %.4g obj %.4g code %d (%s) par %s | se %s | ",
                     "tier %s lost %s | Hdiag %s | warn %s msg %s\n"),
              tag, llv(r), r$opt$objective, r$opt$convergence, r$opt$message,
              paste(signif(r$opt$par, 6), collapse = " "),
              paste(signif(se, 4), collapse = " "),
              if (is.null(an)) "NULL" else an$tier,
              if (is.null(an) || !length(an$lost)) "-" else
                paste(names(an$lost), an$lost, collapse = ","),
              if (is.null(H)) "NA" else paste(signif(diag(H), 3),
                                              collapse = " "),
              wsum(r), msum(r)))
  for (w in attr(r, "w")) cat("   WARN", substr(w, 1, 200), "\n")
}
for (s in 2:4) {
  d <- band_data(s)
  d$y <- as.integer(d$x > 2)
  show(paste("SEP", s, "from (1221,-2.01)"),
       tt(frm(band_form, data = d, family = bernoulli(),
              start = list(beta = c(1221, -2.01)))))
  show(paste("SEP", s, "from (1,-2)"),
       tt(frm(band_form, data = d, family = bernoulli(),
              start = list(beta = c(1, -2)))))
}
cat("DONE\n")
