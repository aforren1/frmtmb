# Reviewer of lane smallsilent, item 6254: do the callers that do not
# read an observed level give the same numbers on base and lane? And is
# the mixed observed + unset call the concatenation of the two calls?
#   Rscript smallsilent-rv-same.R <lane|base>
# Saves smallsilent-rv-same-<arm>.rds; the lane run compares to base's.
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
D <- "C:/Users/adf44/source/r/frmtmb-wt-smallsilent/dev/reviews"
cat("lib:", dirname(find.package("frmtmb")), "\n")
wl <- character(0)
q <- function(e) withCallingHandlers(suppressMessages(e), warning = function(w) {
  wl <<- c(wl, conditionMessage(w)); invokeRestart("muffleWarning")
})
set.seed(100)
d <- data.frame(x = rnorm(60), g = factor(rep(1:30, each = 2)),
                h = factor(rep(1:6, 10)))
d$y <- 1 + 0.5 * d$x + rnorm(30)[d$g] + rnorm(6, 0, 0.7)[d$h] +
  rnorm(60, sd = 2)
f1 <- frm(bf(y ~ x + (1 | g)), family = gaussian(), data = d)
f2 <- frm(bf(y ~ x + (1 + x | g) + (1 | h)), family = gaussian(), data = d)
ic <- list(x = c(-1, 0, 1))
ce <- function(f, ...) q(conditional_effects(f, "x", int_conditions = ic,
                                             ...))[[1]]
out <- list(
  boot_fixef = q(frm_bootstrap(f1, nsim = 20, seed = 1))$t,
  boot_fixef2 = q(frm_bootstrap(f2, nsim = 10, seed = 1))$t,
  boot_null = q(frm_bootstrap(f1, nsim = 10, seed = 3, re_formula = NULL))$t,
  sim = simulate(f2, nsim = 3, seed = 4),
  sim_na = simulate(f2, nsim = 3, seed = 4, re_formula = NA),
  sim_nl = simulate(f2, nsim = 2, seed = 5, re_formula = NULL),
  ce_pop = ce(f2, band = "boot", boot = 30, seed = 6),
  ce_pop_na = ce(f2, band = "boot", boot = 30, seed = 6, re_formula = NA),
  ce_new = ce(f2, band = "boot", boot = 30, seed = 6, re_formula = NULL),
  ce_obs = ce(f2, band = "boot", boot = 30, seed = 6, re_formula = NULL,
              conditions = data.frame(g = "10", h = "2"))
)
# the mixed call against its two halves, on the lane only (base refuses)
if (a[1] == "lane") {
  cm <- data.frame(g = c("10", NA, "99"), h = c("2", "2", NA))
  rownames(cm) <- c("obs", "gunset", "new")
  mix <- ce(f2, band = "boot", boot = 30, seed = 6, re_formula = NULL,
            conditions = cm)
  obs <- ce(f2, band = "boot", boot = 30, seed = 6, re_formula = NULL,
            conditions = cm["obs", ])
  cat("MIXED obs rows identical to the obs-only call:",
      identical(mix$lower__[mix$cond__ == "obs"], obs$lower__) &&
        identical(mix$upper__[mix$cond__ == "obs"], obs$upper__), "\n")
  only_new <- ce(f2, band = "boot", boot = 30, seed = 6, re_formula = NULL,
                 conditions = cm[c("gunset", "new"), ])
  cat("MIXED new rows identical to the new-only call:",
      identical(mix$lower__[mix$cond__ != "obs"], only_new$lower__) &&
        identical(mix$upper__[mix$cond__ != "obs"], only_new$upper__), "\n")
  print(mix[, c("cond__", "x", "estimate__", "lower__", "upper__")])
}
saveRDS(out, file.path(D, paste0("smallsilent-rv-same-", a[1], ".rds")))
if (a[1] == "lane") {
  bs <- readRDS(file.path(D, "smallsilent-rv-same-base.rds"))
  for (nm in names(out)) {
    cat(sprintf("SAME %-12s identical %s\n", nm, identical(out[[nm]], bs[[nm]])))
    if (!identical(out[[nm]], bs[[nm]]) && is.data.frame(out[[nm]])) {
      print(cbind(lane_lo = out[[nm]]$lower__, base_lo = bs[[nm]]$lower__,
                  lane_hi = out[[nm]]$upper__, base_hi = bs[[nm]]$upper__))
    }
  }
}
cat("warnings", length(wl), "\n")
if (length(wl)) print(unique(wl))
cat("done\n")
