# Short check 3 of lane quadanchor: where a run-off fit's time goes.
# SYMSMALL's 15 groups copied <copies> times, alpha started at its
# stall; Rprof by function (total time), plus the time inside each
# escape stage measured by wrapping it.
#   Rscript quadanchor-short3-prof.R <copies>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
spent <- new.env()
timed <- function(name) {
  orig <- get(name, ns)
  spent[[name]] <- 0
  unlockBinding(name, ns)
  assign(name, function(...) {
    t0 <- proc.time()[["elapsed"]]
    on.exit(spent[[name]] <- spent[[name]] + proc.time()[["elapsed"]] - t0)
    orig(...)
  }, ns)
}
for (nm in c("escape_pullback", "quad_settle", "quad_sd_up_escape",
             "check_convergence")) {
  if (exists(nm, ns)) timed(nm)
}
nc <- as.integer(a[1])
set.seed(1001)
d <- data.frame(x = stats::rnorm(60), g = factor(rep(1:15, each = 4)))
d$y <- 0.5 * d$x + stats::rnorm(15, 0, 0.8)[d$g] + stats::rnorm(60)
d <- do.call(rbind, lapply(seq_len(nc), function(i) {
  di <- d
  di$g <- factor(paste0(i, "_", di$g))
  di
}))
pf <- file.path(tempdir(), "qa-short3.prof")
t0 <- proc.time()[["elapsed"]]
Rprof(pf, interval = 0.05)
f <- suppressWarnings(frm(bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1),
                          family = skew_normal(), data = d,
                          quadrature = TRUE, start = list(betad = c(0, 0))))
Rprof(NULL)
tm <- proc.time()[["elapsed"]] - t0
sp <- summaryRprof(pf)$by.total
keep <- c("\"frm\"", "\"escape_stationary\"", "\"escape_pullback\"",
          "\"quad_settle\"", "\"quad_fit\"", "\"RTMB::MakeADFun\"",
          "\"MakeADFun\"", "\"check_convergence\"", "\"quad_sd_up_escape\"",
          "\"optimize_obj\"", "\"nlminb\"", "\"se_probe_fn\"",
          "\"quad_reanchored_fn\"", "\"sdr_of\"")
cat(sprintf("fit %.1f s, rows %d\n", tm, nrow(d)))
print(sp[rownames(sp) %in% keep, c("total.time", "total.pct")])
cat("wrapped stage totals (s):\n")
for (nm in ls(spent)) cat(sprintf("  %-20s %.1f\n", nm, spent[[nm]]))
esc <- f$opt$stationary_escape
cat("escape record:", paste(names(esc), format(esc, digits = 4)), "\n")
cat("END\n")
