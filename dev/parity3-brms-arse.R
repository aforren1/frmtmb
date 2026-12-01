# Lane parity3, item 7075: where brms 2.23.0 refuses se() beside an ARMA
# term with cov = FALSE, and what its program does under cov = FALSE, read
# from brms's own source (the installed namespace), not recalled.
#   Rscript dev/parity3-brms-arse.R > dev/parity3-out/brms-arse.txt 2>&1
.libPaths("C:/Users/adf44/AppData/Local/R/win-library/4.6")
suppressPackageStartupMessages(library(brms))
cat("brms", as.character(packageVersion("brms")), "\n")
ns <- asNamespace("brms")
msg <- "including known standard errors"
hits <- Filter(function(nm) {
  f <- get(nm, envir = ns)
  is.function(f) && any(grepl(msg, deparse(f), fixed = TRUE))
}, ls(ns, all.names = TRUE))
cat("functions holding the message:", hits, "\n\n")
for (nm in hits) {
  src <- deparse(get(nm, envir = ns))
  at <- grep(msg, src, fixed = TRUE)
  cat("----", nm, "lines", max(1, at - 25), "to", at + 3, "\n")
  cat(src[max(1, at - 25):(at + 3)], sep = "\n")
}
# the cov = FALSE latent residual of a non-gaussian family, as the Stan
# code brms writes for it (no se()), so the model the refusal guards is
# on the record
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev"
source(file.path(here, "parity3-skew-data.R"))
d <- ac_data()
cat("\n---- stancode, skew_normal() + ar(t, g), no se()\n")
cat(stancode(bf(y ~ x + ar(t, g)), data = d, family = skew_normal()))
cat("\n---- the refusal itself\n")
r <- tryCatch(stancode(bf(y | se(s, sigma = TRUE) ~ x + ar(t, g)), data = d,
                       family = skew_normal()),
              error = function(e) conditionMessage(e))
cat(r, "\n")
r2 <- tryCatch(stancode(bf(y | se(s, sigma = TRUE) ~ x + ar(t, g)), data = d,
                        family = gaussian()),
               error = function(e) conditionMessage(e))
cat("gaussian:", substr(r2, 1, 200), "\n")
