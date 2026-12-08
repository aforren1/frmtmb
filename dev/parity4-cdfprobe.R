# xbeta() and zero_one_inflated_beta() CDF slots: direct cens()/trunc()
# still refused as brms refuses them; a censored mixture component now
# reads them.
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
for (f in c("xbeta", "zero_one_inflated_beta")) {
  fam <- get(f, asNamespace("frmtmb"))()
  for (fo in list(bf(y | cens(cc) ~ x), bf(y | trunc(ub = 0.99) ~ x))) {
    r <- tryCatch({frm(fo, family = fam, data = d, dry_run = "frame"); "ok"},
                  error = function(e) conditionMessage(e))
    cat(f, deparse(fo[[1]]), ":", substr(r, 1, 150), "\n")
  }
}
r <- tryCatch({
  frm(bf(y | cens(cc) ~ 1), family = mixture(xbeta(), zero_one_inflated_beta()),
      data = d, dry_run = "frame"); "ok"}, error = function(e) conditionMessage(e))
cat("mixture cens:", substr(r, 1, 200), "\n")
cat("DONE\n")
