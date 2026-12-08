# follow-up of dev/parity4-cdfprobe.R: trunc() with every row inside the
# bounds, and censored mixtures with an xbeta() component
args <- commandArgs(TRUE)
lib <- if (length(args) && args[1] != "base") args[1] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
set.seed(3)
n <- 80
d <- data.frame(x = rnorm(n), y = c(0, 1, stats::rbeta(n - 2, 2, 3)),
                cc = sample(c("none", "right", "left"), n, TRUE))
d2 <- d
d2$y <- stats::rbeta(n, 2, 3)
tryr <- function(lab, expr) {
  r <- tryCatch({force(expr); "ok"}, error = function(e) conditionMessage(e))
  cat(lab, ":", substr(r, 1, 160), "\n")
}
for (f in c("xbeta", "zero_one_inflated_beta")) {
  fam <- get(f, asNamespace("frmtmb"))()
  tryr(paste(f, "trunc(ub = 1.5)"),
       frm(bf(y | trunc(ub = 1.5) ~ x), family = fam, data = d,
           dry_run = "frame"))
}
tryr("mixture(xbeta, Beta) cens", frm(bf(y | cens(cc) ~ 1),
     family = mixture(xbeta(), Beta()), data = d2, dry_run = "frame"))
tryr("mixture(xbeta, xbeta) cens", frm(bf(y | cens(cc) ~ 1),
     family = mixture(xbeta(), xbeta()), data = d, dry_run = "frame"))
cat("DONE\n")
