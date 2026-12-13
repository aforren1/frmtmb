# Semantic step 2 of the 0.89.0 consolidation: separation that only a
# proper prior holds ("separation_held", level undetermined). The data are
# d-sep-linear-prior's (seed 801: x ~ U(0, 4), y = x > 2, z = x - 2, 100
# rows), normal(0, s) on the slope of y ~ z, 20 ulp draws of z and x
# (k = 0..19) per scale, and the same draws with no prior.
#   Rscript dev/rel089-ms2-sepheld.R <libs separated by ;>
# Prints one line per fit: code, level, the warnings and messages with
# their certificate reasons, and the standard errors of (Intercept) and z.
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1L]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), " frmtmb", format(packageVersion("frmtmb")),
    " brms", format(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
has_cert <- exists("cert_reason", ns)
grab <- function(expr) {
  w <- list(); m <- list()
  v <- withCallingHandlers(expr,
    warning = function(x) { w[[length(w) + 1L]] <<- x
      invokeRestart("muffleWarning") },
    message = function(x) { m[[length(m) + 1L]] <<- x
      invokeRestart("muffleMessage") })
  list(value = v, w = w, m = m)
}
lab <- function(x) {
  r <- if (has_cert) ns$cert_reason(x) else character(0)
  paste0(class(x)[1L], if (length(r)) paste0("{", paste(r, collapse = "+"), "}"))
}
said <- function(r) paste0("w=[", paste(vapply(r$w, lab, ""), collapse = ","),
                           "] m=[", paste(vapply(r$m, lab, ""), collapse = ","), "]")
sepp_data <- function(k) {
  set.seed(801)
  x <- runif(100, 0, 4)
  d <- data.frame(x = x, y = as.integer(x > 2), z = x - 2)
  d$z <- d$z * (1 + 2e-15 * k)
  d$x <- d$x * (1 + 2e-15 * k)
  d
}
tab <- character(0)
for (s in c(NA, 1e3, 1e5, 1e7)) {
  pr <- if (!is.na(s)) set_prior(sprintf("normal(0, %g)", s), class = "b")
  for (k in 0:19) {
    d <- sepp_data(k)
    r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(), prior = pr))
    fe <- fixef(r$value)
    se <- signif(fe[, "Est.Error"], 4)
    lv <- if (has_cert) r$value$cert$level else "-"
    line <- paste0("code=", r$value$opt$convergence, " level=", lv, " ",
                   said(r))
    cat(sprintf("s=%-5s k=%2d %s se=(%s) named=%s\n",
                format(s), k, line, paste(se, collapse = ", "),
                paste(r$value$cache$se_sep_named, collapse = "+")))
    tab <- c(tab, paste0("s=", format(s), " ", line, " seNaN=",
                         paste(is.nan(fe[, "Est.Error"]), collapse = "+")))
  }
}
cat("TABLE\n")
print(table(tab))
cat("MS2 DONE\n")
